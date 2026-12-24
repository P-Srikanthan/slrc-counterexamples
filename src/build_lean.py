"""Rebuild lean/SLRC_Verified.lean directly from data/certificates_18_to_41.json."""

from __future__ import annotations

from fractions import Fraction
import json
from pathlib import Path

from gen_lean import LEAN_PREAMBLE, cert_to_lean

ROOT = Path(__file__).resolve().parent.parent
DATA_PATH = ROOT / "data" / "certificates_18_to_41.json"
OUT_LEAN = ROOT / "lean" / "SLRC_Verified.lean"


def main() -> None:
    blocks = [LEAN_PREAMBLE]
    thms: list[str] = []

    certs = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    for rec in certs:
        n = rec["n"]
        m = rec["disproves_up_to"]
        v = rec["v"]
        s = [Fraction(a, b) for a, b in zip(rec["s_num"], rec["s_den"])]
        delta = Fraction(rec["delta_num"], rec["delta_den"])
        name = f"cert_n{n}_to_{m}"
        blocks.append(cert_to_lean(name, v, s, m=m, delta=delta))
        thms.append(f"SLRC.{name}_valid")

    blocks.append("\n".join(f"#print axioms {t}" for t in thms))
    blocks.append("#print axioms SLRC.cert_sound_all_rat\n")

    OUT_LEAN.write_text("\n\n".join(blocks), encoding="utf-8")
    print(f"Wrote {OUT_LEAN} ({OUT_LEAN.stat().st_size} bytes, {len(thms)} certificates)")


if __name__ == "__main__":
    main()
