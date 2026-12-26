"""Exact rational verification of all 22 certificates covering n = 18..41."""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path

from continue_analysis import verified_records
from exact_verifier import check_cover_exact

ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT / "data" / "certificates_18_to_41.json"
REFERENCE_PATH = ROOT / "data" / "reference_certificates_18_to_41.json"


def check_attainment(n, speeds, shifts, gamma, time):
    attained = min(abs(s + v * time - round(s + v * time)) for s, v in zip(shifts, speeds))
    if not 0 <= time <= 1 or attained != gamma:
        raise ValueError(f"Invalid maximizing time for n={n}, gamma={gamma}, t={time}")


def compare_witnesses(certs):
    """Verify the exact maxima and return the comparison rows for the manuscript."""
    records, witnesses = verified_records(REFERENCE_PATH)
    symbols = {"Callens": "C", "Davis": "D"}
    references = {}
    for record, witness in zip(records, witnesses):
        n = witness.n
        gamma = witness.radius
        check_attainment(n, witness.speeds, witness.shifts, gamma, Fraction(record["exact_gamma_witness_t"]))
        source = symbols[record["collection"]]
        references.setdefault(n, {})[source] = (gamma, max(witness.speeds), source)

    rows = []
    for record in certs:
        n = record["n"]
        speeds = record["v"]
        shifts = [Fraction(a, b) for a, b in zip(record["s_num"], record["s_den"])]
        gamma = Fraction(record["exact_gamma"])
        delta = Fraction(record["delta_num"], record["delta_den"])
        check_attainment(n, speeds, shifts, gamma, Fraction(record["exact_gamma_witness_t"]))
        if not 0 < gamma <= delta or not check_cover_exact(speeds, shifts, gamma)[0]:
            raise ValueError(f"Interval cover failed at the claimed maximum for n={n}")

        expected = {"C", "D"} if n <= 38 else {"D"}
        if set(references.get(n, {})) != expected:
            raise ValueError(f"Missing comparison data for n={n}")
        best, best_max, source = min(references[n].values())
        rows.append((n, max(speeds), gamma, best, best_max, source))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true", help="Verify exact maxima for the paper's comparison table.")
    args = parser.parse_args()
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

        if not (len(v) == len(set(v)) == len(rec["s_num"]) == len(rec["s_den"]) == n <= m
                and all(type(x) is int and x > 0 for x in v) and max(v) == rec["max_v"]):
            raise ValueError(f"Invalid configuration data for n={n}")
        if not 0 < delta < Fraction(1, m + 1):
            raise ValueError(f"Invalid certificate radius {delta} for n={n}, m={m}")
        ok, ivs, gap = check_cover_exact(v, s, delta, strict=False)
        if not ok or len(ivs) != rec["num_intervals"]:
            raise ValueError(f"Cover verification failed for n={n}, uncovered time {gap}")

        for k in range(n, m + 1):
            covered_n.add(k)
        cov_str = f"[{n}]" if n == m else f"[{n}..{m}]"
        print(
            f"{n:3d}  {cov_str:>8}  {rec['speed_family']:>11}  {rec['max_v']:5d}  "
            f"{str(delta):>22}  {float(Fraction(1,1)/delta):8.4f}  {len(ivs):4d}  PASS"
        )

    expected = set(range(18, 42))
    if covered_n != expected:
        raise ValueError(f"Unexpected coverage, missing {expected - covered_n}, extra {covered_n - expected}")
    print("-" * 82)
    print(f"ALL {len(covered_n)} CONSECUTIVE CASES (n = 18..41) VERIFIED EXACTLY!")

    if args.compare:
        rows = compare_witnesses(certs)
        print("\nC denotes Callens and D denotes the Davis collection.")
        print(f"{'n':>3} {'max v':>5} {'exact gamma':>14} {'1/gamma':>10} {'ref 1/gamma':>12} {'ref max v':>9} {'ref':>4}")
        for n, max_v, g, ref_g, ref_max, source in rows:
            print(f"{n:3d} {max_v:5d} {str(g):>14} {float(1/g):10.6f} {float(1/ref_g):12.6f} {ref_max:9d} {source:>4}")
        improvements = sum(g < ref_g for _, _, g, ref_g, _, _ in rows)
        print(f"{improvements} of {len(rows)} exact maxima improve on the compared witnesses.")


if __name__ == "__main__":
    main()
