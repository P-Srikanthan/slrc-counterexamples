"""Exact peak detection, trust-region Exact-SLP polishing, and rational snapping."""
  - Goal A: Close the ENTIRE open gap n in [18, 94] with exact rational certificates!
  - Goal B: Beat Blanco-Criado-Santos Table 2 records for n in [6, 15]!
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
from scipy.optimize import linprog

from exact_verifier import check_cover_exact, exact_gamma


RESULTS_DIR = Path("results")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

BCS_RECORDS: dict[int, Fraction] = {
    5: Fraction(15, 94),
    6: Fraction(2, 15),
    7: Fraction(25, 214),
    8: Fraction(1, 10),
    9: Fraction(5, 58),
    10: Fraction(27, 349),
    11: Fraction(1, 14),
    12: Fraction(6, 91),
    13: Fraction(1, 16),
    14: Fraction(71, 1228),
    15: Fraction(1, 18),
}


def exact_peaks_fast(v: np.ndarray, s: np.ndarray) -> tuple[float, list[tuple[float, int, int, float]]]:
    """Memory-safe exact piecewise-linear peak finder for f(t) = min_i ||s_i + v_i * t||."""
    n = len(v)
    s_mod = np.mod(s, 1.0)

    # Collect all zeros in (0, 1)
    zeros = [0.0, 1.0]
    for i in range(n):
        vi = int(v[i])
        si = float(s_mod[i])
        k_start = math.ceil(si)
        k_end = math.floor(vi + si)
        for k in range(k_start, k_end + 1):
            z = (k - si) / vi
            if 0.0 < z < 1.0:
                zeros.append(z)
    zeros.sort()
    z_arr = np.array(zeros, dtype=np.float64)
    keep = np.ones(len(z_arr), dtype=bool)
    keep[1:] = np.diff(z_arr) > 1e-13
    z_arr = z_arr[keep]

    mids = 0.5 * (z_arr[:-1] + z_arr[1:])
    phase = s_mod[:, None] + v[:, None] * mids[None, :]
    fl = np.floor(phase)
    f_mid = np.minimum(phase - fl, 1.0 - (phase - fl)).min(axis=0)
    # By concavity on each zero-free interval, f(mid) >= 0.5 * h_max, so threshold 0.48 * max(f_mid)
    # is guaranteed to include the global max and all near-maximal peaks!
    thresh = 0.48 * float(f_mid.max())
    active_m = np.where(f_mid >= thresh)[0]

    z_minus = (fl[:, active_m] - s_mod[:, None]) / v[:, None]
    z_plus = (fl[:, active_m] + 1.0 - s_mod[:, None]) / v[:, None]

    vi = v[:, None, None]
    vj = v[None, :, None]
    coeff = (vi * vj) / (vi + vj)

    # Process active_m in chunks of 128 to keep RAM tiny even at n = 95!
    peaks = []
    A = len(active_m)
    chunk = 128
    for c0 in range(0, A, chunk):
        c1 = min(A, c0 + chunk)
        zm = z_minus[:, None, c0:c1]
        zp = z_plus[None, :, c0:c1]
        h_mat = coeff * (zp - zm)
        h_flat = h_mat.reshape(n * n, c1 - c0)
        best_ij = np.argmin(h_flat, axis=0)
        h_peaks = h_flat[best_ij, np.arange(c1 - c0)]
        for k_idx in range(c1 - c0):
            h = float(h_peaks[k_idx])
            ij = int(best_ij[k_idx])
            i_r = ij // n
            j_f = ij % n
            loc = c0 + k_idx
            t_p = float((v[i_r] * z_minus[i_r, loc] + v[j_f] * z_plus[j_f, loc]) / (v[i_r] + v[j_f]))
            peaks.append((h, i_r, j_f, t_p))

    peaks.sort(key=lambda x: -x[0])
    return peaks[0][0], peaks


def slp_polish_worker(args: tuple[list[int], np.ndarray, int]) -> tuple[float, np.ndarray]:
    v_list, s_init, max_iter = args
    v = np.array(v_list, dtype=np.float64)
    n = len(v)
    # Valid time-shift normalization so s[0] = 0 without corrupting relative phases!
    s = np.mod(s_init - v * (s_init[0] / v[0]), 1.0)
    s[0] = 0.0

    best_g, peaks = exact_peaks_fast(v, s)
    best_s = s.copy()
    radius = min(0.05, 1.5 * best_g)

    for _ in range(max_iter):
        top_k = min(len(peaks), max(4 * n, 60))
        sel = peaks[:top_k]
        m_c = len(sel)
        A_ub = np.zeros((m_c, n), dtype=np.float64)
        b_ub = np.zeros(m_c, dtype=np.float64)
        for row, (h, i, j, _) in enumerate(sel):
            denom = v[i] + v[j]
            if i > 0:
                A_ub[row, i - 1] += v[j] / denom
            if j > 0:
                A_ub[row, j - 1] -= v[i] / denom
            A_ub[row, n - 1] = -1.0
            b_ub[row] = -h

        c = np.zeros(n, dtype=np.float64)
        c[n - 1] = 1.0
        bounds = [(-radius, radius)] * (n - 1) + [(0.0, 0.5)]

        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            radius *= 0.5
            if radius < 1e-9:
                break
            continue

        ds = np.zeros(n, dtype=np.float64)
        ds[1:] = res.x[: n - 1]
        s_try = np.mod(s + ds, 1.0)
        s_try[0] = 0.0
        g_try, peaks_try = exact_peaks_fast(v, s_try)

        if g_try < best_g - 1e-11:
            best_g = g_try
            best_s = s_try
            s = s_try
            peaks = peaks_try
            radius = min(0.1, radius * 1.25)
        else:
            radius *= 0.5
            if radius < 1e-9:
                break

    return best_g, best_s


def snap_certify_fast(
    v: list[int],
    s_float: np.ndarray,
    compute_exact: bool = False,
) -> tuple[Fraction, list[Fraction], int]:
    """Snap float shifts to exact rationals and certify an exact upper bound (or exact gamma)."""
    best_g = Fraction(1, 2)
    best_s = [Fraction(0)] * len(v)
    best_ivs = 0

    for den in (1000, 5000, 20000):
        s_rat = [Fraction(0)] + [Fraction(round(float(x) * den), den) for x in s_float[1:]]
        if compute_exact:
            g, _ = exact_gamma(v, s_rat)
            if g < best_g:
                cov, ivs, _ = check_cover_exact(v, s_rat, g, strict=False)
                if cov:
                    best_g = g
                    best_s = s_rat
                    best_ivs = len(ivs)
        else:
            lo = Fraction(0)
            hi = best_g
            for _ in range(20):
                mid = (lo + hi) / 2
                cov, _, _ = check_cover_exact(v, s_rat, mid, strict=False)
                if cov:
                    hi = mid
                else:
                    lo = mid
            # Keep a clean fraction >= hi
            cand = hi.limit_denominator(20000)
            if cand < hi:
                cand = hi
            cov, ivs, _ = check_cover_exact(v, s_rat, cand, strict=False)
            if cov and cand < best_g:
                best_g = cand
                best_s = s_rat
                best_ivs = len(ivs)
    return best_g, best_s, best_ivs


def run_goal_a(pool: ProcessPoolExecutor) -> list[dict]:
    print("=" * 72, flush=True)
    print(f"GOAL A: Curriculum Exact-SLP closing n in [18, 94] ({os.cpu_count()} CPUs)", flush=True)
    print("=" * 72, flush=True)

    rng = np.random.default_rng(2026)
    prev_pool: list[np.ndarray] = [np.zeros(4)]
    chain: list[dict] = []
    next_uncovered = 18

    for n in range(5, 96):
        if next_uncovered > 94:
            print(f"ALL CASES [18..94] CLOSED! Stopping Goal A at n={n-1}.", flush=True)
            break

        v = list(range(1, n + 1))
        t0 = time.time()

        # Build parallel tasks
        tasks = []
        max_it = 70 if n <= 40 else 55
        n_seeds = 8 if n <= 40 else 6
        n_sh = 8 if n <= 40 else 6
        for prev_s in prev_pool[:n_seeds]:
            for sh in [0.0, 0.25, 0.5, 0.75] + list(rng.random(n_sh - 4)):
                s0 = np.append(prev_s, sh)
                tasks.append((v, s0, max_it))

        # Half/quarter integer starts
        for _ in range(16 if n <= 40 else 10):
            s0 = rng.choice([0.0, 0.25, 0.5, 0.75], size=n) + rng.normal(0, 0.04, size=n)
            s0[0] = 0.0
            tasks.append((v, s0, max_it))

        results = list(pool.map(slp_polish_worker, tasks))
        results.sort(key=lambda x: x[0])

        # Basin-hopping kicks on top 4: BOTH Gaussian perturbations AND 1-3 coordinate random resets!
        kick_tasks = []
        for _, base_s in results[:4]:
            for scale in (0.04, 0.12):
                for _ in range(3):
                    s0 = base_s + rng.normal(0, scale, size=n)
                    s0[0] = 0.0
                    kick_tasks.append((v, s0, max_it + 15))
            # Coordinate-reset kicks (escape local basins!)
            for n_reset in (1, 2, 3):
                for _ in range(4):
                    s0 = base_s.copy()
                    idxs = rng.choice(np.arange(1, n), size=min(n_reset, n - 1), replace=False)
                    s0[idxs] = rng.random(size=len(idxs))
                    kick_tasks.append((v, s0, max_it + 20))
        results.extend(list(pool.map(slp_polish_worker, kick_tasks)))
        results.sort(key=lambda x: x[0])

        # Keep diverse pool for n+1
        prev_pool = []
        for _, s_opt in results:
            if all(np.linalg.norm(s_opt - p) > 0.05 for p in prev_pool):
                prev_pool.append(s_opt)
            if len(prev_pool) >= 8:
                break

        best_g_f, best_s_f = results[0]
        inv_f = 1.0 / best_g_f
        dt = time.time() - t0

        # If we are at (or just reached) next_uncovered, certify an exact rational cover!
        if n >= next_uncovered:
            g_rat, s_rat, n_ivs = snap_certify_fast(v, best_s_f, compute_exact=(n <= 20))
            inv_rat = Fraction(1, 1) / g_rat
            m_max = math.ceil(inv_rat) - 2
            print(
                f"[CERT n={n:2d}] gamma <= {g_rat} (1/g={float(inv_rat):6.3f}) "
                f"==> DISPROVES [{n}..{m_max}] (jump={m_max - n + 1}, ivs={n_ivs}) [{dt:.1f}s]",
                flush=True,
            )
            if m_max >= n:
                rec = {
                    "n": n,
                    "m": m_max,
                    "v": v,
                    "s_num": [x.numerator for x in s_rat],
                    "s_den": [x.denominator for x in s_rat],
                    "delta_num": g_rat.numerator,
                    "delta_den": g_rat.denominator,
                    "inv_delta": float(inv_rat),
                    "num_intervals": n_ivs,
                }
                chain.append(rec)
                (RESULTS_DIR / "goal_a_chain.json").write_text(json.dumps(chain, indent=2))
                next_uncovered = m_max + 1
        else:
            print(
                f"  [warm n={n:2d}] 1/g={inv_f:6.3f} (vs {n+1:2d}, next_uncovered={next_uncovered}) [{dt:.1f}s]",
                flush=True,
            )

    print(f"GOAL A DONE! Chain length={len(chain)}, max m={chain[-1]['m'] if chain else 0}", flush=True)
    return chain


def candidate_vectors_goal_b(n: int) -> list[list[int]]:
    vecs = [
        list(range(2, n + 2)),
        list(range(2, n + 1)) + [n + 2],
        list(range(2, n + 1)) + [2 * n - 2],
        list(range(1, n)) + [n + 2],
        list(range(2, n)) + [n + 1, n + 2],
        list(range(3, n + 3)),
        list(range(2, n + 1)) + [2 * n],
        [k for k in range(1, n + 2) if k != 1],
    ]
    # 2,3,5-smooth heavy
    smooth23 = [k for k in range(2, 6 * n) if (k % 2 == 0 or k % 3 == 0)]
    smooth235 = [k for k in range(2, 6 * n) if (k % 2 == 0 or k % 3 == 0 or k % 5 == 0)]
    vecs.extend([
        smooth23[:n],
        [1] + smooth23[: n - 1],
        smooth235[:n],
        [1] + smooth235[: n - 1],
        smooth235[1 : n + 1],
    ])
    # Drop individual small primes from [1..n+1] or [2..n+2]
    for drop in [1, 5, 7, 11, 13]:
        if drop <= n:
            v1 = [k for k in range(1, n + 2) if k != drop]
            if len(v1) == n:
                vecs.append(v1)
            v2 = [k for k in range(2, n + 3) if k != drop]
            if len(v2) == n:
                vecs.append(v2)
    # Deduplicate
    seen = set()
    uniq = []
    for v in vecs:
        t = tuple(sorted(set(v)))
        if len(t) == n and t not in seen:
            seen.add(t)
            uniq.append(list(t))
    return uniq


def run_goal_b(pool: ProcessPoolExecutor) -> list[dict]:
    print("=" * 72, flush=True)
    print(f"GOAL B: Exact-SLP record hunt for n in [6, 15] ({os.cpu_count()} CPUs)", flush=True)
    print("=" * 72, flush=True)

    rng = np.random.default_rng(777)
    records: list[dict] = []

    for n in range(6, 16):
        bcs = BCS_RECORDS[n]
        best_g = bcs
        best_rec = None
        vecs = candidate_vectors_goal_b(n)
        t0 = time.time()

        for vc in vecs:
            tasks = []
            for _ in range(24):
                s0 = rng.choice([0.0, 0.25, 0.5, 0.75], size=n) + rng.normal(0, 0.05, size=n)
                s0[0] = 0.0
                tasks.append((vc, s0, 75))
            for _ in range(16):
                s0 = rng.random(size=n)
                s0[0] = 0.0
                tasks.append((vc, s0, 75))

            res = list(pool.map(slp_polish_worker, tasks))
            res.sort(key=lambda x: x[0])

            if res[0][0] < float(best_g) * 1.005:
                # Extra basin-hopping polish on top 3!
                kick_tasks = []
                for _, base_s in res[:3]:
                    for scale in (0.02, 0.05, 0.1):
                        for _ in range(3):
                            s0 = base_s + rng.normal(0, scale, size=n)
                            s0[0] = 0.0
                            kick_tasks.append((vc, s0, 90))
                res.extend(list(pool.map(slp_polish_worker, kick_tasks)))
                res.sort(key=lambda x: x[0])

                g_rat, s_rat, n_ivs = snap_certify_fast(vc, res[0][1], compute_exact=True)
                if g_rat < best_g:
                    best_g = g_rat
                    best_rec = {
                        "n": n,
                        "v": vc,
                        "s_num": [x.numerator for x in s_rat],
                        "s_den": [x.denominator for x in s_rat],
                        "gamma_num": g_rat.numerator,
                        "gamma_den": g_rat.denominator,
                        "gamma_float": float(g_rat),
                        "bcs_num": bcs.numerator,
                        "bcs_den": bcs.denominator,
                        "bcs_float": float(bcs),
                        "num_intervals": n_ivs,
                    }
                    print(
                        f"  *** NEW RECORD n={n:2d}! v={vc}: gamma={g_rat} ({float(g_rat):.6f}) "
                        f"< BCS {bcs} ({float(bcs):.6f}) [1/g={1/float(g_rat):.3f} vs {1/float(bcs):.3f}]",
                        flush=True,
                    )

        dt = time.time() - t0
        if best_rec is not None:
            records.append(best_rec)
            (RESULTS_DIR / "goal_b_records.json").write_text(json.dumps(records, indent=2))
        else:
            print(f"  [n={n:2d}] No beat over BCS {bcs} ({float(bcs):.6f}) in {dt:.1f}s", flush=True)

    print(f"GOAL B DONE! Found {len(records)} new records!", flush=True)
    return records


if __name__ == "__main__":
    n_workers = max(1, os.cpu_count() or 2)
    print(f"Starting Exact-SLP search with {n_workers} CPU workers...", flush=True)
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        run_goal_b(pool)
        run_goal_a(pool)
    print("ALL DONE!", flush=True)
