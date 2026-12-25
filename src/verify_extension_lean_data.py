"""Check all emitted Lean numeric literals, without claiming Lean kernel verification."""
import json
import re
from fractions import Fraction as F
from pathlib import Path
from verify_extension import FILES, require
from independent_checker import parse, examine, raw

ROOT = Path(__file__).resolve().parent.parent


def main():
    records = {}
    for filename in FILES:
        for rec in json.loads((ROOT / "data" / filename).read_text()):
            name = f"cert_{rec['origin'].replace('-', '_')}_n{rec['n']}"
            records[name] = rec
    text = (ROOT / "lean" / "SLRC_Extended.lean").read_text()
    blocks = re.findall(r"def (cert_\w+) : Cert := \{(.*?)\n\}", text, re.S)
    require(len(blocks) == len(records) == 28 and set(n for n, _ in blocks) == set(records), "Lean inventory mismatch")
    for name, body in blocks:
        def i(k):
            return int(re.search(r"^  " + k + r" := (\d+)$", body, re.M).group(1))
        def a(k):
            return json.loads(re.search(r"^  " + k + r" := (\[.*\])$", body, re.M).group(1))
        n, m, D, p, q, L = map(i, ("n", "m", "D", "p", "q", "L"))
        v, sn = a("v"), a("sNum")
        s = [F(x, D) for x in sn]
        radius = F(p, q)
        rn, rv, rs, rr = parse(records[name])
        require(n == m == rn and v == rv and s == rs and rr <= radius < F(1, n+1), name)
        require(L > 0 and D > 0 and q > 0, name)
        intervals = [tuple(map(int, z)) for z in re.findall(r"⟨(-?\d+), (-?\d+), (\d+), (-?\d+)⟩", body)]
        require(bool(intervals), name)
        frontier = 0
        for A, B, j, k in intervals:
            require(0 <= j < n and A <= frontier and A <= B and B >= 0, name)
            require(abs(s[j] + v[j]*F(A,L)-k) <= radius and
                    abs(s[j] + v[j]*F(B,L)-k) <= radius, name)
            frontier = max(frontier, B)
        require(frontier >= L, name)
        require(examine(raw(n,v,s,radius))["status"] == "PASS-exact", name)
        print(f"PASS {name}: {len(intervals)} exact interval literals, radius {radius}")
    print("ALL 28 LEAN DATA RECORDS VERIFIED; no Lean kernel execution")


if __name__ == "__main__":
    require(__debug__, "Run without python -O")
    main()
