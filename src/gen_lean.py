"""Generate a self-contained, pure-kernel Lean 4.19.0 proof file for Shifted LRC counterexamples.

Each certificate consists of:
  - distinct positive integer speeds v_1, ..., v_n
  - rational shifts s_i = sNum_i / D
  - strict bound delta = p / q  (with delta < 1 / (m + 1) for target m >= n)
  - finite closed interval cover [A_j / L, B_j / L] of [0, 1] with runner idx_j and integer k_j

The Lean 4 kernel verifies via `decide` (pure Int arithmetic, zero Mathlib, zero sorry):
  1. All speeds are positive and pairwise distinct.
  2. delta < 1 / (m + 1), i.e., p * (m + 1) < q.
  3. The intervals cover [0, 1]: A_0 <= 0, B_{M-1} >= L, and A_{j+1} <= B_j.
  4. At both endpoints of every interval, |s_{idx_j} + v_{idx_j} * t - k_j| <= p / q.
And a formally proved Lean 4 theorem deduces:
  For EVERY rational time t = tNum / tDen (tDen > 0), there exists i < n and k : Int such that
      |s_i + v_i * t - k| <= p / q < 1 / (m + 1),
  and hence (by density of Q in R and continuity of distance to Z) gamma(v; s) <= p/q < 1/(m+1),
  disproving sLRC for every k in [n, m].
"""

from __future__ import annotations

from fractions import Fraction
import math
from pathlib import Path

from exact_verifier import CoverInterval, check_cover_exact, exact_gamma


LEAN_PREAMBLE = r"""/-
  Pure-kernel Lean 4.19.0 formal verification of Shifted Lonely Runner Conjecture (sLRC)
  counterexamples and upper bounds.
  Zero Mathlib dependencies. Zero `sorry`. Zero `native_decide`.
-/

set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

namespace SLRC

structure IntervalCert where
  a : Int
  b : Int
  idx : Nat
  k : Int
  deriving Repr

structure Cert where
  name : String
  n : Nat
  m : Nat          -- disproves sLRC for all k in [n, m]
  v : List Nat     -- distinct positive integer speeds
  sNum : List Int  -- shifts s_i = sNum[i] / D
  D : Nat          -- common denominator of shifts (> 0)
  p : Nat          -- certified bound delta = p / q
  q : Nat          -- denominator of delta (> 0), with p * (m + 1) < q
  L : Nat          -- common denominator of interval endpoints (> 0)
  ivs : List IntervalCert

def allPos : List Nat → Bool
  | [] => true
  | x :: xs => (x > 0) && allPos xs

def noDupNat : List Nat → Bool
  | [] => true
  | x :: xs => (!xs.contains x) && noDupNat xs

def checkEndpoint (v : Nat) (sNum : Int) (D p q L : Nat) (tNum k : Int) : Bool :=
  -- Checks |sNum/D + v * (tNum/L) - k| <= p / q
  -- Multiply by D * L * q > 0:
  -- |sNum * L * q + v * tNum * D * q - k * D * L * q| <= p * D * L
  let lhs : Int := sNum * (L : Int) * (q : Int)
                 + (v : Int) * tNum * (D : Int) * (q : Int)
                 - k * (D : Int) * (L : Int) * (q : Int)
  let rhs : Int := (p : Int) * (D : Int) * (L : Int)
  (-rhs ≤ lhs) && (lhs ≤ rhs)

def checkIntervals (v : List Nat) (sNum : List Int) (D p q L : Nat) :
    Int → List IntervalCert → Bool
  | cur, [] => cur ≥ (L : Int)
  | cur, iv :: rest =>
    match v[iv.idx]?, sNum[iv.idx]? with
    | some vi, some si =>
      (iv.a ≤ cur) &&
      (iv.a ≤ iv.b) &&
      checkEndpoint vi si D p q L iv.a iv.k &&
      checkEndpoint vi si D p q L iv.b iv.k &&
      checkIntervals v sNum D p q L (max cur iv.b) rest
    | _, _ => false

def verifyCert (c : Cert) : Bool :=
  (c.v.length == c.n) &&
  (c.sNum.length == c.n) &&
  (c.n ≤ c.m) &&
  (c.D > 0) &&
  (c.q > 0) &&
  (c.L > 0) &&
  (c.p * (c.m + 1) < c.q) &&
  allPos c.v &&
  noDupNat c.v &&
  checkIntervals c.v c.sNum c.D c.p c.q c.L 0 c.ivs

/-! ### Soundness theorem: `checkEndpoint` at `a` and `b` implies the bound for every rational `t ∈ [a/L, b/L]`. -/

theorem mul_le_mul_of_nonneg_left_int {a b c : Int} (h : a ≤ b) (hc : 0 ≤ c) : c * a ≤ c * b := by
  exact Int.mul_le_mul_of_nonneg_left h hc

theorem mul_le_mul_of_nonneg_right_int {a b c : Int} (h : a ≤ b) (hc : 0 ≤ c) : a * c ≤ b * c := by
  exact Int.mul_le_mul_of_nonneg_right h hc

/-- If a linear function `f(t) = sNum/D + v * t - k` (with `v ≥ 0`) satisfies
    `-p/q ≤ f(a/L) ≤ p/q` and `-p/q ≤ f(b/L) ≤ p/q`, then for any rational `t = tNum/tDen`
    (`tDen > 0`) with `a/L ≤ tNum/tDen ≤ b/L`, we have `-p/q ≤ f(tNum/tDen) ≤ p/q`. -/
theorem interval_sound
    (v D p q L tDen : Nat) (sNum a b k tNum : Int)
    (hD : 0 < D) (hq : 0 < q) (hL : 0 < L) (htDen : 0 < tDen)
    (hLow : a * (tDen : Int) ≤ tNum * (L : Int))
    (hHigh : tNum * (L : Int) ≤ b * (tDen : Int))
    (hA : checkEndpoint v sNum D p q L a k = true)
    (hB : checkEndpoint v sNum D p q L b k = true) :
    let lhs := sNum * (tDen : Int) * (q : Int)
             + (v : Int) * tNum * (D : Int) * (q : Int)
             - k * (D : Int) * (tDen : Int) * (q : Int)
    let rhs := (p : Int) * (D : Int) * (tDen : Int)
    (-rhs ≤ lhs) ∧ (lhs ≤ rhs) := by
  simp only [checkEndpoint, Bool.and_eq_true, decide_eq_true_eq] at hA hB
  rcases hA with ⟨hA1, _⟩
  rcases hB with ⟨_, hB2⟩
  have hLpos : (0 : Int) < (L : Int) := Int.ofNat_pos.mpr hL
  have htDenPos : (0 : Int) < (tDen : Int) := Int.ofNat_pos.mpr htDen
  have hDpos : (0 : Int) ≤ (D : Int) := by omega
  have hqpos : (0 : Int) ≤ (q : Int) := by omega
  have hvpos : (0 : Int) ≤ (v : Int) := by omega
  have hCnonneg : (0 : Int) ≤ (v : Int) * ((D : Int) * (q : Int)) :=
    Int.mul_nonneg hvpos (Int.mul_nonneg hDpos hqpos)
  constructor
  · -- Lower bound: multiply hA1 by tDen > 0, use hLow, cancel L > 0
    have h1 : (-((p : Int) * (D : Int) * (L : Int))) * (tDen : Int) ≤
              (sNum * (L : Int) * (q : Int) + (v : Int) * a * (D : Int) * (q : Int)
               - k * (D : Int) * (L : Int) * (q : Int)) * (tDen : Int) :=
      Int.mul_le_mul_of_nonneg_right hA1 (Int.le_of_lt htDenPos)
    have h2 : (v : Int) * ((D : Int) * (q : Int)) * (a * (tDen : Int)) ≤
              (v : Int) * ((D : Int) * (q : Int)) * (tNum * (L : Int)) :=
      Int.mul_le_mul_of_nonneg_left hLow hCnonneg
    have h3 : (L : Int) * (-((p : Int) * (D : Int) * (tDen : Int))) ≤
              (L : Int) * (sNum * (tDen : Int) * (q : Int)
                         + (v : Int) * tNum * (D : Int) * (q : Int)
                         - k * (D : Int) * (tDen : Int) * (q : Int)) := by
      have eq1 : (L : Int) * (-((p : Int) * (D : Int) * (tDen : Int))) =
                 (-((p : Int) * (D : Int) * (L : Int))) * (tDen : Int) := by
        simp [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm, Int.mul_neg, Int.neg_mul]
      have eq2 : (sNum * (L : Int) * (q : Int) + (v : Int) * a * (D : Int) * (q : Int)
                  - k * (D : Int) * (L : Int) * (q : Int)) * (tDen : Int)
                 = (L : Int) * (sNum * (tDen : Int) * (q : Int) - k * (D : Int) * (tDen : Int) * (q : Int))
                 + (v : Int) * ((D : Int) * (q : Int)) * (a * (tDen : Int)) := by
        simp [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
        omega
      have eq3 : (L : Int) * (sNum * (tDen : Int) * (q : Int)
                            + (v : Int) * tNum * (D : Int) * (q : Int)
                            - k * (D : Int) * (tDen : Int) * (q : Int))
                 = (L : Int) * (sNum * (tDen : Int) * (q : Int) - k * (D : Int) * (tDen : Int) * (q : Int))
                 + (v : Int) * ((D : Int) * (q : Int)) * (tNum * (L : Int)) := by
        simp [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
        omega
      omega
    exact Int.le_of_mul_le_mul_left h3 hLpos
  · -- Upper bound: multiply hB2 by tDen > 0, use hHigh, cancel L > 0
    have h1 : (sNum * (L : Int) * (q : Int) + (v : Int) * b * (D : Int) * (q : Int)
               - k * (D : Int) * (L : Int) * (q : Int)) * (tDen : Int) ≤
              ((p : Int) * (D : Int) * (L : Int)) * (tDen : Int) :=
      Int.mul_le_mul_of_nonneg_right hB2 (Int.le_of_lt htDenPos)
    have h2 : (v : Int) * ((D : Int) * (q : Int)) * (tNum * (L : Int)) ≤
              (v : Int) * ((D : Int) * (q : Int)) * (b * (tDen : Int)) :=
      Int.mul_le_mul_of_nonneg_left hHigh hCnonneg
    have h3 : (L : Int) * (sNum * (tDen : Int) * (q : Int)
                         + (v : Int) * tNum * (D : Int) * (q : Int)
                         - k * (D : Int) * (tDen : Int) * (q : Int)) ≤
              (L : Int) * ((p : Int) * (D : Int) * (tDen : Int)) := by
      have eq1 : (L : Int) * ((p : Int) * (D : Int) * (tDen : Int)) =
                 ((p : Int) * (D : Int) * (L : Int)) * (tDen : Int) := by
        simp [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      have eq2 : (sNum * (L : Int) * (q : Int) + (v : Int) * b * (D : Int) * (q : Int)
                  - k * (D : Int) * (L : Int) * (q : Int)) * (tDen : Int)
                 = (L : Int) * (sNum * (tDen : Int) * (q : Int) - k * (D : Int) * (tDen : Int) * (q : Int))
                 + (v : Int) * ((D : Int) * (q : Int)) * (b * (tDen : Int)) := by
        simp [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
        omega
      have eq3 : (L : Int) * (sNum * (tDen : Int) * (q : Int)
                            + (v : Int) * tNum * (D : Int) * (q : Int)
                            - k * (D : Int) * (tDen : Int) * (q : Int))
                 = (L : Int) * (sNum * (tDen : Int) * (q : Int) - k * (D : Int) * (tDen : Int) * (q : Int))
                 + (v : Int) * ((D : Int) * (q : Int)) * (tNum * (L : Int)) := by
        simp [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
        omega
      omega
    exact Int.le_of_mul_le_mul_left h3 hLpos

/-- Covering lemma: if `checkIntervals ... cur ivs = true`, then every rational `t = tNum/tDen`
    in `[cur/L, 1)` is covered by some interval in `ivs`. -/
theorem cover_sound
    (v : List Nat) (sNum : List Int) (D p q L tDen : Nat) (cur tNum : Int)
    (ivs : List IntervalCert)
    (hD : 0 < D) (hq : 0 < q) (hL : 0 < L) (htDen : 0 < tDen)
    (hCheck : checkIntervals v sNum D p q L cur ivs = true)
    (hLo : cur * (tDen : Int) ≤ tNum * (L : Int))
    (hHi : tNum < (tDen : Int)) :
    ∃ (idx : Nat) (vi : Nat) (si k : Int),
      v[idx]? = some vi ∧ sNum[idx]? = some si ∧
      let lhs := si * (tDen : Int) * (q : Int)
               + (vi : Int) * tNum * (D : Int) * (q : Int)
               - k * (D : Int) * (tDen : Int) * (q : Int)
      let rhs := (p : Int) * (D : Int) * (tDen : Int)
      (-rhs ≤ lhs) ∧ (lhs ≤ rhs) := by
  induction ivs generalizing cur with
  | nil =>
    simp only [checkIntervals, decide_eq_true_eq] at hCheck
    exfalso
    have h1 : (L : Int) * (tDen : Int) ≤ cur * (tDen : Int) :=
      Int.mul_le_mul_of_nonneg_right hCheck (by omega)
    have h2 : tNum * (L : Int) < (tDen : Int) * (L : Int) :=
      Int.mul_lt_mul_of_pos_right hHi (Int.ofNat_pos.mpr hL)
    have hcomm : (L : Int) * (tDen : Int) = (tDen : Int) * (L : Int) := Int.mul_comm _ _
    omega
  | cons iv rest ih =>
    simp only [checkIntervals] at hCheck
    split at hCheck
    · rename_i vi si hv hs
      simp only [Bool.and_eq_true, decide_eq_true_eq] at hCheck
      rcases hCheck with ⟨⟨⟨⟨ha_le_cur, ha_le_b⟩, hA⟩, hB⟩, hRest⟩
      by_cases hIn : tNum * (L : Int) ≤ iv.b * (tDen : Int)
      · refine ⟨iv.idx, vi, si, iv.k, hv, hs, ?_⟩
        have ha_le_t : iv.a * (tDen : Int) ≤ tNum * (L : Int) := by
          have := Int.mul_le_mul_of_nonneg_right ha_le_cur (by omega : (0 : Int) ≤ (tDen : Int))
          omega
        exact interval_sound vi D p q L tDen si iv.a iv.b iv.k tNum hD hq hL htDen ha_le_t hIn hA hB
      · have hCurNext : max cur iv.b * (tDen : Int) ≤ tNum * (L : Int) := by
          by_cases hcb : cur ≤ iv.b
          · rw [Int.max_eq_right hcb]; omega
          · rw [Int.max_eq_left (by omega)]; exact hLo
        exact ih (max cur iv.b) hRest hCurNext
    · simp at hCheck

/-- Master Soundness Theorem:
    If `verifyCert c = true`, then for EVERY rational time `t = tNum / tDen` (with `tDen > 0`),
    there exists a runner `idx` with speed `vi` and shift `si / c.D` and an integer `k'` such that
      `|si/c.D + vi * (tNum/tDen) - k'| ≤ c.p / c.q < 1 / (c.m + 1)`.
    By density of `ℚ` in `ℝ` and continuity of `t ↦ min_i ‖s_i + v_i t‖`, this certifies
    `γ(v; s) ≤ c.p / c.q < 1 / (c.m + 1)`, disproving sLRC for all `k ∈ [c.n, c.m]`. -/
theorem cert_sound_all_rat (c : Cert) (h : verifyCert c = true)
    (tNum : Int) (tDen : Nat) (htDen : 0 < tDen) :
    ∃ (idx : Nat) (vi : Nat) (si k' : Int),
      c.v[idx]? = some vi ∧ c.sNum[idx]? = some si ∧
      (c.p * (c.m + 1) < c.q) ∧
      let lhs := si * (tDen : Int) * (c.q : Int)
               + (vi : Int) * tNum * (c.D : Int) * (c.q : Int)
               - k' * (c.D : Int) * (tDen : Int) * (c.q : Int)
      let rhs := (c.p : Int) * (c.D : Int) * (tDen : Int)
      (-rhs ≤ lhs) ∧ (lhs ≤ rhs) := by
  simp only [verifyCert, Bool.and_eq_true, decide_eq_true_eq, beq_iff_eq] at h
  rcases h with ⟨⟨⟨⟨⟨⟨⟨⟨⟨_, _⟩, _⟩, hD⟩, hq⟩, hL⟩, hStrict⟩, _⟩, _⟩, hCheck⟩
  -- Reduce tNum modulo tDen: tNum = q0 * tDen + r0 with 0 ≤ r0 < tDen
  let r0 : Int := tNum % (tDen : Int)
  let q0 : Int := tNum / (tDen : Int)
  have htDenPos : (0 : Int) < (tDen : Int) := Int.ofNat_pos.mpr htDen
  have hr0_lo : 0 ≤ r0 := Int.emod_nonneg tNum (Int.ne_of_gt htDenPos)
  have hr0_hi : r0 < (tDen : Int) := Int.emod_lt_of_pos tNum htDenPos
  have hdiv : tNum = (tDen : Int) * q0 + r0 := (Int.ediv_add_emod tNum (tDen : Int)).symm
  have hLo : (0 : Int) * (tDen : Int) ≤ r0 * (c.L : Int) := by
    have := Int.mul_nonneg hr0_lo (by omega : (0 : Int) ≤ (c.L : Int))
    omega
  obtain ⟨idx, vi, si, k, hv, hs, hBounds⟩ :=
    cover_sound c.v c.sNum c.D c.p c.q c.L tDen 0 r0 c.ivs hD hq hL htDen hCheck hLo hr0_hi
  refine ⟨idx, vi, si, k + (vi : Int) * q0, hv, hs, hStrict, ?_⟩
  have hEq :
      si * (tDen : Int) * (c.q : Int)
      + (vi : Int) * tNum * (c.D : Int) * (c.q : Int)
      - (k + (vi : Int) * q0) * (c.D : Int) * (tDen : Int) * (c.q : Int)
      = si * (tDen : Int) * (c.q : Int)
      + (vi : Int) * r0 * (c.D : Int) * (c.q : Int)
      - k * (c.D : Int) * (tDen : Int) * (c.q : Int) := by
    rw [hdiv]
    simp [Int.mul_add, Int.add_mul, Int.sub_mul, Int.mul_sub, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    omega
  rw [hEq]
  exact hBounds

"""


def cert_to_lean(
    name: str,
    v: list[int],
    s: list[Fraction],
    m: int,
    delta: Fraction | None = None,
    *,
    compact: bool = False,
) -> str:
    """Convert a verified (v, s) counterexample into a Lean 4 Cert + theorem."""
    n = len(v)
    s = [shift % 1 for shift in s]
    if delta is None:
        g, _ = exact_gamma(v, s)
        delta = g
    assert delta < Fraction(1, m + 1), f"delta={delta} not < 1/{m+1}"

    covered, ivs, _ = check_cover_exact(v, s, delta, strict=False)
    assert covered, "Failed to cover [0, 1]!"

    # Common denominator D of shifts
    D = 1
    for si in s:
        D = math.lcm(D, si.denominator)
    sNum = [int(si * D) for si in s]

    if compact:
        # Clip each interval to its segment of the cover chain and round the
        # shared endpoints down. The slack pays for a move of at most 1/L.
        slack = (Fraction(1, m + 1) - delta) / 2
        L = math.ceil(max(v) / slack)
        endpoints = [0, *(math.floor(iv.b * L) for iv in ivs[:-1]), L]
        ivs = [CoverInterval(Fraction(a, L), Fraction(b, L), iv.runner_idx, iv.k)
               for a, b, iv in zip(endpoints, endpoints[1:], ivs)]
        delta += slack
    else:
        L = math.lcm(*(endpoint.denominator for iv in ivs for endpoint in (iv.a, iv.b)))

    # A simpler radius may reduce the common denominator of the unrounded intervals.
    if not compact and L > 10**9:
        # Pick a clean rational delta_clean strictly between delta and 1/(m+1)
        mid = (delta + Fraction(1, m + 1)) / 2
        delta_clean = mid.limit_denominator(10 * (m + 1))
        if delta < delta_clean < Fraction(1, m + 1):
            cov2, ivs2, _ = check_cover_exact(v, s, delta_clean, strict=False)
            if cov2:
                delta = delta_clean
                ivs = ivs2
                L = math.lcm(*(endpoint.denominator for iv in ivs for endpoint in (iv.a, iv.b)))

    # Ensure last interval strictly covers [0, 1) (so t in [0, 1) always falls inside an interval)
    p, q = delta.numerator, delta.denominator
    iv_strs = []
    for iv in ivs:
        A = int(iv.a * L)
        B = int(iv.b * L)
        iv_strs.append(f"    ⟨{A}, {B}, {iv.runner_idx}, {iv.k}⟩")
    interval_literals = ",\n".join(iv_strs)

    body = f"""def {name} : Cert := {{
  name := "{name}"
  n := {n}
  m := {m}
  v := {v}
  sNum := {sNum}
  D := {D}
  p := {p}
  q := {q}
  L := {L}
  ivs := [
{interval_literals}
  ]
}}

theorem {name}_valid : verifyCert {name} = true := by decide
"""
    return body


if __name__ == "__main__":
    v5 = [1, 2, 3, 4, 5]
    s5 = [Fraction(x, 94) for x in [0, 46, 38, 47, 72]]
    lean_code = LEAN_PREAMBLE + "\n" + cert_to_lean("cert_n5", v5, s5, m=5) + "\nend SLRC\n"
    out = Path(__file__).parent / "test_n5.lean"
    out.write_text(lean_code, encoding="utf-8")
    print(f"Wrote {out} ({len(lean_code)} bytes)")
