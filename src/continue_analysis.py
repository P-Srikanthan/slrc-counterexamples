"""Check known shifted lonely runner covers and search the remaining sizes.

From the repository root, run `python3 src/continue_analysis.py --verify-only`
for an exact, standard-library-only audit of n=42 through 94. Omit
`--verify-only` to search with NumPy and SciPy. `--backend cuda` also uses
PyTorch with CUDA. A search miss reports the best candidate seen in that run.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from fractions import Fraction
import json
import math
from pathlib import Path
from tempfile import NamedTemporaryFile

from exact_verifier import check_cover_exact, exact_gamma


ROOT = Path(__file__).resolve().parents[1]
BASELINE = ROOT / "data" / "certificates_18_to_41.json"
PRIOR = ROOT / "data" / "certificates_prior_42_to_94.json"


@dataclass(frozen=True)
class Witness:
    speeds: list[int]
    shifts: list[Fraction]
    radius: Fraction

    @property
    def n(self) -> int:
        return len(self.speeds)

    @property
    def through(self) -> int:
        # A size m is covered exactly when m + 1 < 1/radius.
        return math.ceil(1 / self.radius) - 2


def verified_records(path: Path) -> tuple[list[dict], list[Witness]]:
    records = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(records, list):
        raise ValueError(f"{path}: expected a list of certificate records")

    witnesses = []
    for index, record in enumerate(records, start=1):
        try:
            n = record["n"]
            speeds = record["v"]
            nums, dens = record["s_num"], record["s_den"]
            radius = Fraction(record["delta_num"], record["delta_den"])
            through = record.get("disproves_up_to", record.get("m", n))
            if (type(n) is not int or n < 1 or type(through) is not int or through < n
                    or len(speeds) != n or any(type(v) is not int or v <= 0 for v in speeds)
                    or len(set(speeds)) != n or len(nums) != n or len(dens) != n):
                raise ValueError("invalid speeds, shifts, or size range")
            shifts = [Fraction(a, b) for a, b in zip(nums, dens)]
            if not 0 < radius < Fraction(1, through + 1):
                raise ValueError("radius must be strictly below the claimed threshold")
            covered, _, _ = check_cover_exact(speeds, shifts, radius)
            if not covered:
                raise ValueError("intervals do not cover the circle")
        except (KeyError, TypeError, ValueError, ZeroDivisionError) as error:
            raise ValueError(f"{path}, record {index}: {error}") from error
        witnesses.append(Witness(speeds, shifts, radius))
    return records, witnesses


def velocity_candidates(n, witnesses, args):
    from smooth_speeds import smooth_vector

    lower = sorted((w for w in witnesses if w.n < n), key=lambda w: (-w.n, w.radius))
    seen = set()
    if lower and not args.smooth_only:
        base = lower[0]
        base_speeds = set(base.speeds)
        for prime in args.p_max:
            pool = smooth_vector(n + base.n, prime)
            added = [v for v in pool if v not in base_speeds][:n - base.n]
            speeds = base.speeds + added
            key = tuple(sorted(speeds))
            if key not in seen:
                seen.add(key)
                yield f"extend-{base.n}-with-{prime}-smooth", speeds, base.shifts

    for prime in args.p_max:
        speeds = smooth_vector(n, prime)
        key = tuple(speeds)
        if key in seen:
            continue
        seen.add(key)
        warm = next((w.shifts for w in lower if w.speeds == speeds[:w.n]), None)
        yield f"{prime}-smooth", speeds, warm


def search_candidates(speeds, warm, radius, args, seed):
    import numpy as np
    from smooth_speeds import boxcar_1opt_worker

    warm_array = None if warm is None else np.array(warm, dtype=np.float64)
    if warm_array is not None:
        # Place the new runners and polish before any boxcar sweep moves the old phases.
        task = (speeds, radius, args.grid, args.bins, 0, seed)
        gamma, _, shifts = boxcar_1opt_worker(task, warm_array)
        yield gamma, shifts

    if args.backend == "cpu":
        rng = np.random.default_rng(seed)
        for trial in range(args.trials):
            phases = None
            if warm_array is not None and trial % 2 == 0:
                phases = warm_array + rng.normal(0, 0.15 * radius, len(warm_array))
            task = (speeds, radius, args.grid, args.bins, args.sweeps, seed + trial)
            gamma, _, shifts = boxcar_1opt_worker(task, phases)
            yield gamma, shifts
        return

    from gpu_boxcar import gpu_boxcar_batch
    from gpu_hybrid_solver import gpu_softmin_hinge_from_seeds
    from slp_polish import slp_polish_worker

    box = gpu_boxcar_batch(
        speeds, radius, K=args.trials, G=args.grid, B=args.bins,
        n_sweeps=args.sweeps, seed=seed, warm_s=warm_array,
    )
    box_shifts = [s for _, s in box]
    # Reuse the best boxcar phases across the independently jittered refinements.
    batch_size = max(1, args.trials // 2)
    seeds = np.stack(box_shifts)[np.arange(batch_size) % len(box_shifts)]
    refined = []
    if args.hinge_steps:
        refined = gpu_softmin_hinge_from_seeds(
            speeds, radius, seeds, K_chunk=min(16, batch_size), G=args.grid,
            steps=args.hinge_steps, seed=seed + args.trials,
        )
    for phases in box_shifts[:6] + [s for _, _, s in refined[:10]]:
        yield slp_polish_worker((speeds, phases, 150))


def certify(speeds, phases, family, seed):
    n = len(speeds)
    for denominator in (20_000, 1_000_000, 100_000_000):
        shifts = [Fraction(round(float(s) * denominator) % denominator, denominator) for s in phases]
        covers_threshold, _, _ = check_cover_exact(speeds, shifts, Fraction(1, n + 1), strict=True)
        if not covers_threshold:
            continue

        radius, time = exact_gamma(speeds, shifts)
        covered, intervals, _ = check_cover_exact(speeds, shifts, radius)
        attained = min(abs(s + v * time - round(s + v * time)) for s, v in zip(shifts, speeds))
        if not covered or attained != radius or not 0 < radius < Fraction(1, n + 1):
            raise RuntimeError(f"Exact peak and interval verification disagree at n={n}")
        witness = Witness(speeds, shifts, radius)
        record = {
            "n": n,
            "disproves_up_to": witness.through,
            "v": speeds,
            "s_num": [s.numerator for s in shifts],
            "s_den": [s.denominator for s in shifts],
            "delta_num": radius.numerator,
            "delta_den": radius.denominator,
            "exact_gamma_witness_t": str(time),
            "num_intervals": len(intervals),
            "max_v": max(speeds),
            "speed_family": family,
            "search_seed": seed,
        }
        return record, witness
    return None


def save_records(path: Path, records: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            json.dump(records, handle, indent=2)
            handle.write("\n")
            handle.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def print_coverage(start, end, witnesses):
    ranges = range(start, end + 1)
    missing = [n for n in ranges if not any(w.n <= n <= w.through for w in witnesses)]
    print(f"Exact certificates cover {len(ranges) - len(missing)}/{len(ranges)} sizes in [{start}, {end}].")
    print("Unresolved by these certificates " + (", ".join(map(str, missing)) or "none"), flush=True)
    return missing


def write_lean(path, start, end, witnesses):
    from gen_lean import LEAN_PREAMBLE, cert_to_lean

    entries = []
    axioms = []
    through = start - 1
    for n in range(start, end + 1):
        if n <= through:
            continue
        eligible = [w for w in witnesses if w.n <= n <= w.through]
        if not eligible:
            continue
        witness = min(eligible, key=lambda w: (w.radius, sum(w.speeds)))
        through = min(end, witness.through)
        name = f"cert_n{witness.n}_to_{through}"
        entries.append(cert_to_lean(name, witness.speeds, witness.shifts, through, witness.radius, compact=True))
        axioms.append(f"#print axioms SLRC.{name}_valid")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n\n".join([
        LEAN_PREAMBLE, *entries, "end SLRC", *axioms, "#print axioms SLRC.cert_sound_all_rat\n",
    ]), encoding="utf-8")
    print(f"Wrote {len(entries)} Lean certificates to {path}.", flush=True)


def search_size(n, witnesses, args):
    best = math.inf
    family_count = 2 * len(args.p_max) + 1
    for i, (family, speeds, warm) in enumerate(velocity_candidates(n, witnesses, args)):
        family_seed = args.seed + (n * family_count + i) * 6 * args.trials
        for j, excess in enumerate((0.35, 0.55, 0.10)):
            target = n + 1 + excess
            seed = family_seed + j * 2 * args.trials
            print(f"n={n} {family} max_v={max(speeds)} target={target:.2f}", flush=True)
            for estimate, phases in search_candidates(speeds, warm, 1 / target, args, seed):
                best = min(best, estimate)
                if estimate <= 1 / (n + 1) + 1e-8:
                    result = certify(speeds, phases, family, seed)
                    if result is not None:
                        return result, best
    return None, best


def run_search(args, missing, records, witnesses):
    for n in missing:
        if any(w.n <= n <= w.through for w in witnesses):
            continue
        result, best = search_size(n, witnesses, args)
        if result is None:
            print(f"MISS n={n} best observed 1/gamma={1 / best:.6f} (need > {n + 1})", flush=True)
            continue
        record, witness = result
        records.append(record)
        save_records(args.output, records)
        witnesses.append(witness)
        print(f"CERTIFIED n={n} through {witness.through}, gamma={witness.radius}, saved to {args.output}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--start", type=int, default=42)
    parser.add_argument("--end", type=int, default=94)
    parser.add_argument("--verify-only", action="store_true", help="Check all input and checkpoint certificates.")
    parser.add_argument("--exclude-prior", action="store_true", help="Omit the bundled public witnesses above 41.")
    parser.add_argument("--certificates", type=Path, action="append", default=[], help="Add a certificate JSON file.")
    parser.add_argument("--output", type=Path, default=ROOT / "results" / "certificates_42_onward.json",
                        help="Read or update the exact search checkpoint at this path.")
    parser.add_argument("--lean-out", type=Path, help="Write a standalone Lean certificate file for the verified sizes.")
    parser.add_argument("--backend", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--p-max", nargs="+", type=int, default=[11, 13], help="Smoothness bounds to try.")
    parser.add_argument("--smooth-only", action="store_true", help="Use the first n smooth speeds in each family.")
    parser.add_argument("--trials", type=int, help="Trajectories per search target. CPU 4 and CUDA 256 by default.")
    parser.add_argument("--grid", type=int, help="Number of sampled times. CPU 8192 and CUDA 32768 by default.")
    parser.add_argument("--bins", type=int, help="Number of phase bins. CPU 2048 and CUDA 4096 by default.")
    parser.add_argument("--sweeps", type=int, help="Boxcar sweeps. CPU 60 and CUDA 180 by default.")
    parser.add_argument("--hinge-steps", type=int, default=650, help="CUDA hinge steps. Use 0 to skip refinement.")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    defaults = (4, 8192, 2048, 60) if args.backend == "cpu" else (256, 32768, 4096, 180)
    for name, default in zip(("trials", "grid", "bins", "sweeps"), defaults):
        if getattr(args, name) is None:
            setattr(args, name, default)
    if not 1 <= args.start <= args.end:
        parser.error("require 1 <= --start <= --end")
    if min(args.trials, args.grid, args.bins, args.sweeps) < 1 or min(args.p_max) < 2:
        parser.error("search budgets must be positive and smoothness bounds must be at least 2")
    if args.seed < 0 or args.hinge_steps < 0:
        parser.error("--seed and --hinge-steps must be nonnegative")

    paths = [BASELINE, *args.certificates]
    if not args.exclude_prior:
        paths.append(PRIOR)
    if args.lean_out is not None and args.lean_out.resolve() in {p.resolve() for p in [*paths, args.output]}:
        parser.error("--lean-out must be distinct from the certificate JSON paths")
    try:
        witnesses = [w for path in paths for w in verified_records(path)[1]]
        records, checkpoint = verified_records(args.output) if args.output.exists() else ([], [])
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
    witnesses.extend(checkpoint)
    missing = print_coverage(args.start, args.end, witnesses)
    if missing and not args.verify_only:
        try:
            import numpy  # noqa: F401
            import scipy.optimize  # noqa: F401
            if args.backend == "cuda":
                import torch
                if not torch.cuda.is_available():
                    parser.error("--backend cuda requires a CUDA-enabled PyTorch installation and GPU")
        except ImportError as error:
            parser.error(f"search dependency unavailable ({error}). Install NumPy and SciPy, plus PyTorch for CUDA.")
        run_search(args, missing, records, witnesses)
        print_coverage(args.start, args.end, witnesses)
    if args.lean_out is not None:
        write_lean(args.lean_out, args.start, args.end, witnesses)


if __name__ == "__main__":
    main()
