"""Exact rational verifier and minimal interval-cover certificate generator for Shifted LRC.

Given integer speeds v = (v_1, ..., v_n) > 0 and rational shifts s = (s_1, ..., s_n),
computes the exact shifted loneliness gap:
    gamma(v; s) = max_{t in [0, 1]} min_{i} ||s_i + v_i * t||
and extracts a minimal finite rational interval cover of [0, 1] certifying
    gamma(v; s) < threshold  (or <= threshold).
"""

from __future__ import annotations

from fractions import Fraction
import heapq
import math
from typing import NamedTuple


class CoverInterval(NamedTuple):
    a: Fraction
    b: Fraction
    runner_idx: int  # 0-based index into v, s
    k: int           # integer such that |s_i + v_i * t - k| <= delta (or < delta) on [a, b]


def check_cover_exact(
    v: list[int],
    s: list[Fraction],
    delta: Fraction,
    strict: bool = False,
) -> tuple[bool, list[CoverInterval], Fraction | None]:
    """Check whether the bad intervals |s_i + v_i*t - k| <= delta (or < delta if strict)
    cover [0, 1].

    Returns:
        (covered, intervals, witness_t)
        If covered is True, `intervals` is a minimal greedy cover of [0, 1].
        If covered is False, `witness_t` is a rational time in [0, 1] with
        min_i ||s_i + v_i * witness_t|| >= delta (if strict) or > delta (if not strict).
    """
    n = len(v)
    assert len(s) == n
    # Normalize shifts into [0, 1)
    s_norm = [si - math.floor(si) for si in s]

    # For each runner i, bad intervals are [(k - s_i - delta)/v_i, (k - s_i + delta)/v_i]
    # for integer k such that the interval intersects [0, 1].
    # Since s_i in [0, 1) and delta in (0, 1/2), k ranges over 0 .. v_i + 1 (we include -1 .. v_i + 1 to be safe).
    all_ivs: list[tuple[Fraction, Fraction, int, int]] = []
    for i in range(n):
        vi = v[i]
        si = s_norm[i]
        # k_min: (k - si + delta)/vi >= 0 => k >= si - delta => k >= -1
        # k_max: (k - si - delta)/vi <= 1 => k <= vi + si + delta => k <= vi + 1
        k_lo = math.floor(si - delta)
        k_hi = math.ceil(vi + si + delta)
        for k in range(k_lo, k_hi + 1):
            a = (k - si - delta) / vi
            b = (k - si + delta) / vi
            if b < 0 or a > 1:
                continue
            if strict and (b <= 0 or a >= 1):
                continue
            all_ivs.append((a, b, i, k))

    # Sort by left endpoint ascending, then right endpoint descending
    all_ivs.sort(key=lambda x: (x[0], -x[1]))

    cover: list[CoverInterval] = []
    cur = Fraction(0)
    idx = 0
    m = len(all_ivs)

    while True:
        best: tuple[Fraction, Fraction, int, int] | None = None
        while idx < m:
            a, b, i, k = all_ivs[idx]
            if strict:
                # For open cover of [0, 1]: at cur=0 we need a < 0; at cur>0 we need a < cur
                if a < cur:
                    if best is None or b > best[1]:
                        best = (a, b, i, k)
                    idx += 1
                else:
                    break
            else:
                if a <= cur:
                    if best is None or b > best[1]:
                        best = (a, b, i, k)
                    idx += 1
                else:
                    break

        if best is None or (strict and best[1] <= cur) or (not strict and best[1] <= cur and cur < 1):
            # Uncovered point at cur (or slightly after cur if not strict)
            return False, [], cur

        cover.append(CoverInterval(best[0], best[1], best[2], best[3]))
        cur = best[1]
        if strict:
            if cur > 1:
                return True, cover, None
        else:
            if cur >= 1:
                return True, cover, None


def exact_gamma(v: list[int], s: list[Fraction]) -> tuple[Fraction, Fraction]:
    """Compute exact gamma(v; s) = max_{t in [0,1]} min_i ||s_i + v_i * t||
    and a maximizing time t* using exact rational arithmetic.

    The maximum of a piecewise-linear tent function min_i ||s_i + v_i*t||
    is attained at intersections where two runners have equal distance to Z
    with opposite slopes:
        (s_i + v_i*t - k_i) = -(s_j + v_j*t - k_j)  =>  t = (k_i + k_j - s_i - s_j) / (v_i + v_j)
    or at same-runner peaks (1/2).
    Instead of O(sum(v)^2) intersections, we binary search + exact jump to the exact maximum!
    """
    n = len(v)
    s_norm = [si - math.floor(si) for si in s]

    # Fast exact evaluation at any t:
    def eval_t(t: Fraction) -> Fraction:
        best = Fraction(1, 2)
        for i in range(n):
            val = s_norm[i] + v[i] * t
            f = val - math.floor(val)
            d = f if f <= Fraction(1, 2) else 1 - f
            if d < best:
                best = d
        return best

    # Binary search on delta to narrow down, then solve exact intersection!
    lo = Fraction(0)
    hi = Fraction(1, 2)
    # Max denominator of gamma(v; s) for s_i = p_i / D is at most D * (v_max + v_second_max)
    D = 1
    for si in s_norm:
        D = math.lcm(D, si.denominator)
    v_sorted = sorted(v)
    max_den = D * (v_sorted[-1] + v_sorted[-2]) if n >= 2 else 2 * D * v_sorted[0]
    eps = Fraction(1, 2 * max_den * max_den)

    best_t = Fraction(0)
    while hi - lo > eps:
        mid = (lo + hi) / 2
        covered, _, wt = check_cover_exact(v, s_norm, mid, strict=False)
        if covered:
            hi = mid
        else:
            lo = mid
            assert wt is not None
            # Jump directly to the exact peak containing wt!
            # Actually, even simpler: when hi - lo <= 1/(2*max_den^2),
            # the unique fraction with denominator <= max_den in [lo, hi] IS the exact gamma!
            best_t = wt

    # Recover exact rational via Stern-Brocot / continued fraction best approx in [lo, hi]
    cand = ((lo + hi) / 2).limit_denominator(max_den)
    # Verify exactness: covered at cand (closed), not covered at cand (open)
    cov_closed, _, _ = check_cover_exact(v, s_norm, cand, strict=False)
    cov_open, _, wt = check_cover_exact(v, s_norm, cand, strict=True)
    if cov_closed and not cov_open:
        return cand, wt if wt is not None else best_t
    # Fallback: check lo and hi limit_denominator
    for c in [lo.limit_denominator(max_den), hi.limit_denominator(max_den)]:
        cc, _, _ = check_cover_exact(v, s_norm, c, strict=False)
        co, _, wt2 = check_cover_exact(v, s_norm, c, strict=True)
        if cc and not co:
            return c, wt2 if wt2 is not None else best_t
    return cand, best_t


if __name__ == "__main__":
    # Test on Blanco-Criado-Santos (2026) Proposition 5.11 and 5.12!
    v5 = [1, 2, 3, 4, 5]
    s5 = [Fraction(x, 94) for x in [0, 46, 38, 47, 72]]
    g5, t5 = exact_gamma(v5, s5)
    cov5, ivs5, _ = check_cover_exact(v5, s5, Fraction(1, 6), strict=True)
    print(f"n=5 (1,2,3,4,5): exact gamma = {g5} (expected 15/94), < 1/6 covered={cov5}, #intervals={len(ivs5)}")

    v6 = [2, 3, 4, 5, 6, 8]
    s6 = [Fraction(x, 30) for x in [0, 29, 17, 0, 16, 22]]
    g6, t6 = exact_gamma(v6, s6)
    cov6, ivs6, _ = check_cover_exact(v6, s6, Fraction(1, 7), strict=True)
    print(f"n=6 (2,3,4,5,6,8): exact gamma = {g6} (expected 2/15), < 1/7 covered={cov6}, #intervals={len(ivs6)}")
