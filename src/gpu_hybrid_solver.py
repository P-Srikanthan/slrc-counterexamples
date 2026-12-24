"""Hybrid GPU solver: WalkSAT Folded-Boxcar Global 1-Opt + Simultaneous Softmin-Hinge.

Combines global 1-coordinate teleportation (Boxcar 1-opt) with simultaneous
all-runner continuous refinement (Softmin-Hinge) and Exact-SLP polishing:
  - Stage 1: GPU Boxcar 1-Opt (K=256) finds strong global phase basins.
  - Stage 2: GPU Simultaneous Softmin-Hinge + WalkSAT refines all n shifts jointly.
  - Stage 3: Exact-SLP polishes top candidates and snaps to exact rational certificates.
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import time
import numpy as np
import torch
import torch.nn.functional as F

from slp_polish import slp_polish_worker, snap_certify_fast
from smooth_speeds import smooth_vector
from gpu_boxcar import gpu_boxcar_batch


DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
OUT_DIR = Path("results")
OUT_DIR.mkdir(parents=True, exist_ok=True)


@torch.no_grad()
def gpu_softmin_hinge_from_seeds(
    v_list: list[int],
    delta: float,
    s_init_np: np.ndarray,
    K_chunk: int = 32,
    G: int = 16384,
    steps: int = 700,
    seed: int = 42,
) -> list[tuple[float, float, np.ndarray]]:
    """Run Simultaneous All-Runner Softmin-Hinge + WalkSAT starting DIRECTLY from
    Boxcar-jammed shift vectors s_init_np of shape (K, n)!"""
    torch.manual_seed(seed)
    K, n = s_init_np.shape
    v64 = torch.tensor(v_list, dtype=torch.float64, device=DEVICE)
    base_t64 = torch.arange(G, dtype=torch.float64, device=DEVICE) / G
    dt = 1.0 / G

    s = torch.tensor(s_init_np, dtype=torch.float32, device=DEVICE)
    # Add tiny diversity jitter to the second half of trajectories so duplicates explore differently
    if K >= 4:
        noise = torch.randn((K // 2, n), dtype=torch.float32, device=DEVICE) * (0.15 * delta)
        s[K // 2 :] = torch.remainder(s[K // 2 :] + noise, 1.0)

    phase_base = torch.remainder(v64[:, None] * base_t64[None, :], 1.0).to(torch.float32).unsqueeze(0)
    v_f32 = v64.to(torch.float32).view(1, n, 1)
    del v64, base_t64

    m_adam = torch.zeros_like(s)
    v_adam = torch.zeros_like(s)
    beta1, beta2, eps = 0.9, 0.999, 1e-8

    w_g = torch.ones((K, G), dtype=torch.float32, device=DEVICE)
    best_gamma = torch.full((K,), 1.0, dtype=torch.float32, device=DEVICE)
    best_uncov = torch.full((K,), G, dtype=torch.int32, device=DEVICE)
    best_s = s.clone()
    grad_s = torch.empty_like(s)

    for step in range(steps):
        frac = step / max(1, steps - 1)
        # Tighter tau & lr since we are ALREADY in good global basins!
        tau = delta * (0.20 * ((0.015 / 0.20) ** frac))
        inv_tau = 1.0 / tau
        lr = delta * (0.001 + 0.5 * (0.10 - 0.001) * (1.0 + math.cos(math.pi * frac)))
        delta_eff = delta * (0.985 + 0.015 * min(1.0, frac * 2.0))
        use_quartic = (step >= steps // 3)

        is_eval = (step % 20 == 0) or (step >= steps - 25)
        jitter = 0.5 * dt if is_eval else float(torch.rand(1, device=DEVICE).item()) * dt
        pb_jit = phase_base + v_f32 * jitter

        do_ws_add = (step >= 120 and step % 30 == 0)
        do_ws_dec = (step >= 120 and step % 120 == 0)

        for c0 in range(0, K, K_chunk):
            c1 = min(K, c0 + K_chunk)
            s_c = s[c0:c1, :, None]
            ph = torch.remainder(s_c + pb_jit, 1.0)
            d = torch.minimum(ph, 1.0 - ph)
            d_min = d.min(dim=1).values

            if is_eval:
                cur_g = d_min.max(dim=1).values
                cur_u = (d_min > delta).sum(dim=1).to(torch.int32)
                imp = cur_g < best_gamma[c0:c1]
                if imp.any():
                    best_gamma[c0:c1] = torch.where(imp, cur_g, best_gamma[c0:c1])
                    best_uncov[c0:c1] = torch.where(imp, cur_u, best_uncov[c0:c1])
                    best_s[c0:c1][imp] = torch.remainder(s[c0:c1][imp], 1.0)

            wc = w_g[c0:c1]
            if do_ws_add:
                wc.add_(0.8 * (d_min > delta).to(torch.float32))
            if do_ws_dec:
                wc.mul_(0.82).clamp_(min=1.0)

            exc = F.relu(d_min - delta_eff)
            if use_quartic:
                dL_dd = wc * (exc + (exc * exc * exc) / (delta * delta + 1e-12))
            else:
                dL_dd = wc * exc

            w_soft = torch.exp(-(d - d_min.unsqueeze(1)) * inv_tau)
            w_soft.div_(w_soft.sum(dim=1, keepdim=True) + 1e-12)
            sgn = torch.where(ph < 0.5, 1.0, -1.0)
            grad_s[c0:c1] = (dL_dd.unsqueeze(1) * w_soft * sgn).mean(dim=2)

        t_step = step + 1
        m_adam.mul_(beta1).add_(grad_s, alpha=1.0 - beta1)
        v_adam.mul_(beta2).addcmul_(grad_s, grad_s, value=1.0 - beta2)
        m_hat = m_adam / (1.0 - beta1 ** t_step)
        v_hat = v_adam / (1.0 - beta2 ** t_step)
        s.sub_(lr * m_hat / (torch.sqrt(v_hat) + eps))
        s.remainder_(1.0)

    top_k = min(12, K)
    vals, idxs = torch.topk(best_gamma, k=top_k, largest=False)
    out = []
    for g_val, idx in zip(vals.tolist(), idxs.tolist()):
        out.append((g_val, best_uncov[idx].item() / G, best_s[idx].cpu().numpy().astype(np.float64)))
    return out


def load_warm_bank() -> dict[tuple[int, int], np.ndarray]:
    """Load previously certified shifts from results/ or data/ keyed by (n, p_max)."""
    bank: dict[tuple[int, int], np.ndarray] = {}
    for p in [Path("data/certificates_18_to_41.json"), OUT_DIR / "certificates_hybrid.json"]:
        if p.exists():
            try:
                for r in json.loads(p.read_text(encoding="utf-8")):
                    s_arr = np.array([a / b for a, b in zip(r["s_num"], r["s_den"])], dtype=np.float64)
                    fam = str(r.get("speed_family", ""))
                    pm = r.get("p_max", int(fam.split("-")[0]) if "-smooth" in fam else 11)
                    bank[(r["n"], pm)] = s_arr
            except Exception:
                pass
    return bank


def run_hybrid() -> list[dict]:
    print("=" * 72, flush=True)
    print(f"HYBRID BOXCAR + SOFTMIN-HINGE SOLVER on {DEVICE}", flush=True)
    if torch.cuda.is_available():
        print(f"GPU: {torch.cuda.get_device_name(0)}", flush=True)
    print("=" * 72, flush=True)

    out_path = OUT_DIR / "certificates_hybrid.json"
    hits: list[dict] = json.loads(out_path.read_text(encoding="utf-8")) if out_path.exists() else []
    done_set = {r["n"] for r in hits}
    warm_bank = load_warm_bank()
    print(f"Loaded {len(warm_bank)} warm starts from previous certified runs.", flush=True)

    n_workers = max(1, os.cpu_count() or 2)
    targets = [42, 43, 44, 45, 46, 47, 48]

    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for n in targets:
            if n in done_set:
                continue
            t0 = time.time()
            best_m = n - 1
            best_rec = None
            best_inv_f = 0.0

            for pm in [11, 13]:
                vc = smooth_vector(n, pm)
                # Find closest smaller warm start with same pm (or larger warm start trimmed!)
                warm_s = None
                for prev_n in range(n - 1, 29, -1):
                    if (prev_n, pm) in warm_bank:
                        warm_s = warm_bank[(prev_n, pm)]
                        break
                if warm_s is None:
                    for next_n in range(n + 1, n + 4):
                        if (next_n, pm) in warm_bank:
                            warm_s = warm_bank[(next_n, pm)][: n - 1]
                            break

                for M in [n + 1.35, n + 1.55]:
                    delta = 1.0 / M
                    seed_base = 90000 * n + 100 * pm + int(M * 100)

                    # Stage 1: Global 1-Opt Boxcar on GPU (K=256, G=32768, B=4096, 180 sweeps!)
                    t_b0 = time.time()
                    box_cands = gpu_boxcar_batch(
                        vc, delta, K=256, G=32768, B=4096, n_sweeps=180,
                        seed=seed_base, warm_s=warm_s,
                    )
                    dt_box = time.time() - t_b0

                    # Build K=128 seed matrix from top Boxcar results (tile top 8 -> 128!)
                    top_box_s = np.stack([s_c for _, s_c in box_cands], axis=0)
                    reps = max(1, 128 // len(top_box_s))
                    s_seeds = np.tile(top_box_s, (reps, 1))[:128]  # (128, n)

                    # Stage 2: Simultaneous Softmin-Hinge Unjamming on GPU (G=32768, K_chunk=16)!
                    t_h0 = time.time()
                    hinge_cands = gpu_softmin_hinge_from_seeds(
                        vc, delta, s_seeds, K_chunk=16, G=32768, steps=650,
                        seed=seed_base + 777,
                    )
                    dt_hinge = time.time() - t_h0

                    # Stage 3: Polish top 6 from Boxcar + top 10 from Softmin-Hinge with Fixed Exact-SLP!
                    slp_tasks = (
                        [(vc, s_c, 150) for _, s_c in box_cands[:6]]
                        + [(vc, s_c, 150) for _, _, s_c in hinge_cands[:10]]
                    )
                    slp_res = list(pool.map(slp_polish_worker, slp_tasks))
                    box_best_slp = 1.0 / min(x[0] for x in slp_res[:6])
                    hinge_best_slp = 1.0 / min(x[0] for x in slp_res[6:])
                    slp_res.sort(key=lambda x: x[0])
                    slp_g, s_opt = slp_res[0]
                    inv_f = 1.0 / slp_g
                    if inv_f > best_inv_f:
                        best_inv_f = inv_f

                    print(
                        f"  [n={n:2d} pm={pm:2d} max_v={vc[-1]:3d} M={M:5.2f}] "
                        f"box({dt_box:.1f}s) u={box_cands[0][0]:.5f} slp={box_best_slp:5.2f} | "
                        f"hinge({dt_hinge:.1f}s) grid={1.0/hinge_cands[0][0]:5.2f} u={hinge_cands[0][1]:.5f} slp={hinge_best_slp:5.2f} "
                        f"(need > {n+1})",
                        flush=True,
                    )
                    if inv_f > n + 1 + 1e-4:
                        g_rat, s_rat, n_ivs = snap_certify_fast(vc, s_opt, compute_exact=False)
                        inv_rat = Fraction(1, 1) / g_rat
                        m_max = math.ceil(inv_rat) - 2
                        if m_max > best_m:
                            best_m = m_max
                            best_rec = {
                                "n": n, "m": m_max, "p_max": pm, "v": vc,
                                "s_num": [x.numerator for x in s_rat],
                                "s_den": [x.denominator for x in s_rat],
                                "delta_num": g_rat.numerator,
                                "delta_den": g_rat.denominator,
                                "inv_delta": float(inv_rat),
                                "num_intervals": n_ivs,
                            }
                            warm_bank[(n, pm)] = np.array([float(x) for x in s_rat], dtype=np.float64)
                        if best_m >= n:
                            break
                if best_m >= n:
                    break

            dt = time.time() - t0
            if best_rec is not None and best_m >= n:
                hits.append(best_rec)
                out_path.write_text(json.dumps(hits, indent=2))
                print(
                    f"[CERTIFIED] n={n:2d} (pm={best_rec['p_max']}) in {dt:.1f}s: "
                    f"1/delta={best_rec['inv_delta']:.3f} ==> disproves [{n}..{best_m}] "
                    f"(ivs={best_rec['num_intervals']})",
                    flush=True,
                )
            else:
                print(f"[MISS] n={n:2d} (best 1/g={best_inv_f:.3f}) in {dt:.1f}s", flush=True)

    print(f"HYBRID BOXCAR <-> SOFTMIN-HINGE COMPLETE! Total hits = {len(hits)}", flush=True)
    return hits


if __name__ == "__main__":
    run_hybrid()
