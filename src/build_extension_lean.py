"""Generate separate Lean source for the extension; generation is not kernel verification."""
from fractions import Fraction
import json
from pathlib import Path
from gen_lean import LEAN_PREAMBLE, cert_to_lean
from verify_extension import FILES, verify

ROOT = Path(__file__).resolve().parent.parent


def main():
    blocks = [LEAN_PREAMBLE]
    names = []
    for filename in FILES:
        for rec in json.loads((ROOT / "data" / filename).read_text()):
            n = verify(rec, rec["certificate_id"])
            name = f"cert_{rec['origin'].replace('-', '_')}_n{n}"
            shifts = [Fraction(a, b) for a, b in zip(rec["s_num"], rec["s_den"])]
            delta = Fraction(rec["delta_num"], rec["delta_den"])
            blocks.append(cert_to_lean(name, rec["v"], shifts, m=n, delta=delta))
            names.append(name)
    blocks.append("end SLRC")
    blocks.append("\n".join(f"#print axioms SLRC.{name}_valid" for name in names))
    blocks.append("#print axioms SLRC.cert_sound_all_rat")
    path = ROOT / "lean" / "SLRC_Extended.lean"
    path.write_text("\n\n".join(blocks) + "\n")
    print(f"Generated {len(names)} records in {path.name}; run Lean separately.")


if __name__ == "__main__":
    main()
