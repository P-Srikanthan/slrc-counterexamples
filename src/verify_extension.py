"""Recheck the December 25 extension with three exact interval-cover algorithms."""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path

from exact_verifier import check_cover_exact
from independent_checker import parse, id_of, examine, distance

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FILES = {
    "certificate_n41_improved.json": {41},
    "certificates_63_to_66.json": {63, 64, 65, 66},
    "certificates_external_20261225.json": set(range(43, 58)) | {65, 67} | set(range(79, 85)),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(rec, expected_id=None):
    n, v, s, radius = parse(rec)
    require(radius < Fraction(1, n + 1), f"n={n}: non-strict radius")
    require(id_of(n, v, s, radius) == expected_id, f"n={n}: certificate identity mismatch")
    result = examine(rec)
    require(result["status"] == "PASS-exact", f"n={n}: independent verification failed")
    covered, intervals, _ = check_cover_exact(v, s, radius, strict=False)
    require(covered, f"n={n}: repository verifier failed")
    if "num_intervals" in rec:
        require(len(intervals) == rec["num_intervals"], f"n={n}: greedy count mismatch")
    if "strict_margin" in rec:
        require(Fraction(rec["strict_margin"]) == Fraction(1, n + 1) - radius,
                f"n={n}: margin mismatch")
    if "exact_gamma_witness_t" in rec:
        t = Fraction(rec["exact_gamma_witness_t"])
        require(0 <= t <= 1 and distance(v, s, t) == radius, f"n={n}: maximum witness mismatch")
    return n


def main(all_audit=False):
    # The independent checker contains internal assertions; do not disable them.
    require(__debug__, "Run without python -O")
    extension = set()
    for filename, expected in FILES.items():
        records = json.loads((DATA / filename).read_text())
        found = set()
        for rec in records:
            n = verify(rec, rec["certificate_id"])
            require(n not in found, f"{filename}: duplicate n={n}")
            found.add(n)
            print(f"PASS {rec['origin']:22} n={n:2} delta={Fraction(rec['delta_num'], rec['delta_den'])}")
        require(found == expected, f"{filename}: inventory mismatch")
        extension |= found - {41}
    require(len(extension) == 26, "extension inventory mismatch")
    print(f"ALL {len(extension)} ADDITIONAL DIMENSIONS VERIFIED EXACTLY (plus n=41 control)")
    if all_audit:
        data = json.loads((DATA / "audit_pass_records_20261225.json").read_text())
        require(len(data) == 148 and len({r['id'] for r in data}) == 148, "audit inventory mismatch")
        found = {verify(rec["raw"], rec["id"]) for rec in data}
        require(found == extension, "audit dimension mismatch")
        print("ALL 148 STRICT TARGET AUDIT RECORDS VERIFIED EXACTLY")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--all-audit", action="store_true", help="also replay 148 strict audit records")
    main(cli.parse_args().all_audit)
