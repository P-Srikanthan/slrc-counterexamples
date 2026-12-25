"""Exact rational verification of the original n = 18..41 certificates and the extension."""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path

from exact_verifier import check_cover_exact

ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT / "data" / "certificates_18_to_41.json"


def main() -> None:
    certs = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    covered_n: set[int] = set()

    print(f"{'n':>3}  {'covers':>8}  {'family':>11}  {'max_v':>5}  {'delta':>22}  {'1/delta':>8}  {'ivs':>4}  {'status'}")
    print("-" * 82)
    for rec in certs:
        n = rec["n"]
        m = rec["disproves_up_to"]
        v = rec["v"]
        s = [Fraction(a, b) for a, b in zip(rec["s_num"], rec["s_den"])]
        delta = Fraction(rec["delta_num"], rec["delta_den"])

        assert len(v) == n and len(set(v)) == n and all(x > 0 for x in v)
        assert delta < Fraction(1, m + 1), f"delta={delta} not < 1/{m+1}"
        ok, ivs, gap = check_cover_exact(v, s, delta, strict=False)
        assert ok, f"Verification FAILED for n={n} at t={gap}"

        for k in range(n, m + 1):
            covered_n.add(k)
        cov_str = f"[{n}]" if n == m else f"[{n}..{m}]"
        print(
            f"{n:3d}  {cov_str:>8}  {rec['speed_family']:>11}  {rec['max_v']:5d}  "
            f"{str(delta):>22}  {float(Fraction(1,1)/delta):8.4f}  {len(ivs):4d}  PASS"
        )

    expected = set(range(18, 42))
    assert covered_n == expected, f"Missing cases: {expected - covered_n}"
    print("-" * 82)
    print(f"ALL {len(covered_n)} CONSECUTIVE CASES (n = 18..41) VERIFIED EXACTLY!")


if __name__ == "__main__":
    main()
    from verify_extension import main as verify_extension
    verify_extension()
