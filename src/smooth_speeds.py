"""Smooth speed-vector generator and CPU WalkSAT Folded-Boxcar 1-Opt solver.

Generates p-smooth velocity vectors and runs WalkSAT Folded-Boxcar 1-Opt
followed by Exact-SLP polishing and exact rational interval-cover certification.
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

from slp_polish import exact_peaks_fast, slp_polish_worker, snap_certify_fast
from exact_verifier import check_cover_exact


OUT_DIR = Path("results")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def smooth_vector(n: int, p_max: int) -> list[int]:
    """Return the first n positive integers whose prime factors are all <= p_max."""
    primes = []
    for k in range(2, p_max + 1):
        if all(k % p != 0 for p in primes):
            primes.append(k)
    out = []
    x = 1
    while len(out) < n:
        tmp = x
        for p in primes:
            while tmp % p == 0:
                tmp //= p
        if tmp == 1:
            out.append(x)
        x += 1
    return out


def boxcar_1opt_worker(
    args: tuple[list[int], float, int, int, int, int],
    warm_s: np.ndarray | None = None,
) -> tuple[float, float, np.ndarray]:
    """Run Folded-Boxcar Global 1-Opt (with dynamic weights + LNS) for fixed (v, delta),
    then polish with Fixed Exact-SLP!

    Returns: (slp_gamma, final_uncov_frac, s_opt)
    """
    v_list, delta, G, B, n_sweeps, seed = args
    rng = np.random.default_rng(seed)
    n = len(v_list)
    v = np.array(v_list, dtype=np.float64)

    t_grid = (np.arange(G, dtype=np.float64) + 0.5) / G  # (G,)
    # Precompute bins_all[i, g] = floor((-v[i] * t_g mod 1) * B) mod B
    bins_all = np.floor(np.mod(-v[:, None] * t_grid[None, :], 1.0) * B).astype(np.int32) % B
    w_box = int(math.floor(delta * B))
    win_len = 2 * w_box + 1

    # Helper: compute best shift bin for runner i given weight array `w` on G
    def best_shift_for_runner(i: int, w: np.ndarray) -> tuple[float, np.ndarray]:
        F = np.bincount(bins_all[i], weights=w, minlength=B)
        # Circular boxcar sum via triplicated prefix sum
        F3 = np.concatenate([F, F, F])
        cs = np.empty(3 * B + 1, dtype=np.float64)
        cs[0] = 0.0
        np.cumsum(F3, out=cs[1:])
        # Window centered at b (in middle copy B..2B-1): [b - w_box, b + w_box]
        starts = np.arange(B, 2 * B) - w_box
        win = cs[starts + win_len] - cs[starts]
        best_b = int(np.argmax(win))
        s_val = (best_b + 0.5) / B
        # Exact boolean coverage row on t_grid
        phase = np.mod(s_val + v[i] * t_grid, 1.0)
        cov = np.minimum(phase, 1.0 - phase) <= delta
        return s_val, cov

    # Initialize an optional prefix from a previous witness, then place the rest.
    s = np.zeros(n, dtype=np.float64)
    rows = np.zeros((n, G), dtype=np.bool_)
    cnt = np.zeros(G, dtype=np.int32)
    warm_count = 0 if warm_s is None else len(warm_s)
    if warm_s is not None:
        s[:warm_count] = np.mod(warm_s, 1.0)
        phase = np.mod(s[:warm_count, None] + v[:warm_count, None] * t_grid, 1.0)
        rows[:warm_count] = np.minimum(phase, 1.0 - phase) <= delta
        cnt[:] = rows[:warm_count].sum(axis=0, dtype=np.int32)
    order = warm_count + rng.permutation(n - warm_count)
    for i in order:
        w = (cnt == 0).astype(np.float64)
        if w.sum() == 0:
            s_val = float(rng.random())
            phase = np.mod(s_val + v[i] * t_grid, 1.0)
            cov = np.minimum(phase, 1.0 - phase) <= delta
        else:
            s_val, cov = best_shift_for_runner(int(i), w)
        s[i] = s_val
        rows[i] = cov
        cnt += cov

    # 2. WalkSAT / dynamic-weight global 1-opt sweeps + LNS
    dw = np.ones(G, dtype=np.float64)
    best_uncov = int((cnt == 0).sum())
    best_s_grid = s.copy()

    for sw in range(n_sweeps):
        if best_uncov == 0:
            break
        perm = rng.permutation(n)
        for i in perm:
            i = int(i)
            cnt -= rows[i]
            uncov_mask = cnt == 0
            if not uncov_mask.any():
                # Other n-1 runners already cover all of G!
                cnt += rows[i]
                best_uncov = 0
                best_s_grid = s.copy()
                break
            w = np.where(uncov_mask, dw, 0.0)
            s_val, cov = best_shift_for_runner(i, w)
            s[i] = s_val
            rows[i] = cov
            cnt += cov

        cur_uncov = int((cnt == 0).sum())
        if cur_uncov < best_uncov:
            best_uncov = cur_uncov
            best_s_grid = s.copy()
            if best_uncov == 0:
                break

        # Dynamic weight update
        dw[cnt == 0] += 1.0
        if (sw + 1) % 12 == 0:
            dw = np.maximum(1.0, 0.6 * dw)

        # Ruin-and-recreate (LNS) every 18 sweeps if stalled
        if (sw + 1) % 18 == 0 and best_uncov > 0:
            k_ruin = min(3, n - 1)
            ruin_ids = rng.choice(n, size=k_ruin, replace=False)
            for ri in ruin_ids:
                cnt -= rows[ri]
            for ri in rng.permutation(ruin_ids):
                ri = int(ri)
                w = np.where(cnt == 0, dw, 0.0)
                if w.sum() == 0:
                    w = np.ones(G, dtype=np.float64)
                s_val, cov = best_shift_for_runner(ri, w)
                s[ri] = s_val
                rows[ri] = cov
                cnt += cov

    # 3. Polish best_s_grid with Fixed Exact-SLP!
    slp_g, s_opt = slp_polish_worker((v_list, best_s_grid, 80))
    return slp_g, best_uncov / G, s_opt


def candidate_p_max(n: int) -> list[int]:
    if n <= 24:
        return [5, 7]
    elif n <= 35:
        return [7, 11]
    elif n <= 55:
        return [7, 11, 13]
    elif n <= 75:
        return [11, 13, 17]
    else:
        return [13, 17, 19]


def run_chain() -> list[dict]:
    n_workers = max(1, os.cpu_count() or 2)
    print("=" * 72, flush=True)
    print(f"Smooth-vector Boxcar 1-Opt + Exact-SLP ({n_workers} CPUs)", flush=True)
    print("=" * 72, flush=True)

    chain: list[dict] = []
    n = 20
    # Note: n=21 is already Lean-verified! We still start at n=20 (which may jump over 21 too!).

    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        while n <= 94:
            t0 = time.time()
            G = 8192 if n <= 35 else (16384 if n <= 65 else 24576)
            B = 1024 if n <= 40 else 2048
            n_sweeps = 60 if n <= 40 else 80

            best_m = n - 1
            best_rec = None
            best_inv_f = 0.0

            for pm in candidate_p_max(n):
                vc = smooth_vector(n, pm)
                # Try aggressive target M first (for multi-case chaining jumps!), plus safe target n+1.5
                targets_M = [n + 2.5, n + 1.5] if n <= 35 else [n + 3.5, n + 2.0, n + 1.3]
                for M in targets_M:
                    delta = 1.0 / M
                    n_seeds = 6 if n <= 40 else 4
                    tasks = [(vc, delta, G, B, n_sweeps, 10000 * n + 100 * pm + int(M * 10) + sd) for sd in range(n_seeds)]
                    res = list(pool.map(boxcar_1opt_worker, tasks))
                    res.sort(key=lambda x: x[0])
                    slp_g, uncov, s_opt = res[0]
                    inv_f = 1.0 / slp_g
                    if inv_f > best_inv_f:
                        best_inv_f = inv_f
                    print(
                        f"  [n={n:2d} pm={pm:2d} max_v={vc[-1]:3d} M={M:5.1f}] "
                        f"uncov={uncov:.5f}, SLP 1/g={inv_f:6.3f} (need > {n+1})",
                        flush=True,
                    )
                    if inv_f > n + 1 + 1e-4:
                        g_rat, s_rat, n_ivs = snap_certify_fast(vc, s_opt, compute_exact=False)
                        inv_rat = Fraction(1, 1) / g_rat
                        m_max = math.ceil(inv_rat) - 2
                        if m_max > best_m:
                            best_m = m_max
                            best_rec = {
                                "n": n,
                                "m": m_max,
                                "p_max": pm,
                                "v": vc,
                                "s_num": [x.numerator for x in s_rat],
                                "s_den": [x.denominator for x in s_rat],
                                "delta_num": g_rat.numerator,
                                "delta_den": g_rat.denominator,
                                "inv_delta": float(inv_rat),
                                "num_intervals": n_ivs,
                            }
                        # If we got a nice jump (>= 2 cases or >= 94), move on immediately!
                        if best_m >= n + 1 or best_m >= 94:
                            break
                if best_m >= n + 1 or best_m >= 94:
                    break

            dt = time.time() - t0
            if best_rec is not None and best_m >= n:
                chain.append(best_rec)
                (OUT_DIR / "certificates_cpu.json").write_text(json.dumps(chain, indent=2))
                print(
                    f"[CERTIFIED] n={n:2d} (pm={best_rec['p_max']}) in {dt:.1f}s: "
                    f"1/delta={best_rec['inv_delta']:.3f} ==> disproves [{n}..{best_m}] "
                    f"(jump={best_m - n + 1}, ivs={best_rec['num_intervals']})",
                    flush=True,
                )
                n = best_m + 1
            else:
                print(f"[MISS] n={n:2d} (best 1/g={best_inv_f:.3f}) in {dt:.1f}s, stepping to n={n+1}", flush=True)
                n += 1

    print(f"CHAIN COMPLETE! Certified {len(chain)} base certificates!", flush=True)
    return chain


if __name__ == "__main__":
    run_chain()
