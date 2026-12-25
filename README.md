# The Cure to the Loneliness Epidemic: Making the Shifted Lonely Runner Less Lonely for $18 \le n \le 41$

**Authors:** Shreyas Narayanan\*, Prahalad Srikanthan\*, Abhishek Sekar\* (*equal first authorship*)

This repository contains formally verified counterexamples to the Shifted Lonely Runner Conjecture (sLRC) for all 24 consecutive dimensions $n = 18, 19, \dots, 41$, together with the search code, exact rational verifier, Lean 4.19.0 pure-kernel formalization, and accompanying manuscript.

## December 25 computational addendum

The original theorem, its 22 certificates covering 18–41, and its existing Lean proof file remain unchanged. This addendum contains four direct search witnesses for **63, 64, 65, and 66**, not previously in this repository (not claims of first-ever discovery). It also re-verifies 23 previously reported external certificates for **43–57, 65, 67, 79–84**, with explicit provenance. Dimension 65 overlaps, yielding 26 additional distinct dimensions, or 50 of the 77 original gap dimensions altogether.

| Search witness n | Exact maximum loneliness | Strict margin | Greedy intervals |
|---:|---:|---:|---:|
| 63 | `628221651/40625000000` | `3271987/20312500000` | 2237 |
| 64 | `1531456061/101000000000` | `291071207/1313000000000` | 2339 |
| 65 | `154522617/10250000000` | `25753639/338250000000` | 2381 |
| 66 | `201980203/13600000000` | `67326399/911200000000` | 2439 |

The combined failure range, including previously cited literature, is [5,41], [43,57], [63,67], [79,84], and all n >= 95. No witness is certified in this inventory for 42, 58–62, 68–78, or 85–94; this is not a proof of the conjecture there. The additional search targeted 43–94, not 42.

### Reproduce the extension

```bash
python src/assemble_extension_data.py    # reproduce curated JSONs from archived checkpoints
python src/verify_all.py                  # original and extension primary witnesses
python src/verify_extension.py --all-audit # independently recheck 148 strict target audit records
python src/build_extension_lean.py       # generate separate Lean source
python src/verify_extension_lean_data.py # check all 28 emitted numeric records
lean lean/SLRC_Extended.lean             # requires Lean 4.19.0; not executed here
cd paper && latexmk -pdf main.tex        # build the updated manuscript
```

The original greedy rational checker, independent Fraction interval union, and integer-scaled coverage sweep agree on all primary records; supplied maximizing times are checked exactly. The new generated Lean file has not been kernel-tested because Lean was unavailable in the extension environment. No formal-verification claim is made for the extension. The original Lean file is not replaced.

### New files

- `data/certificates_63_to_66.json`: the four direct project-search witnesses and their exact margins, maximizing times and audit IDs.
- `data/certificates_external_20261225.json`: 23 independently rechecked public certificates. Attribution and precise source links are stored per record.
- `data/certificate_n41_improved.json`: improved verified upper bound for n=41 (control only).
- `data/audit_pass_records_20261225.json`: all 148 strict target records in the iteration-12 validator checkpoint.
- `src/independent_checker.py`, `src/verify_extension.py`, `src/build_extension_lean.py`, `src/verify_extension_lean_data.py`: independent checker, standalone replay, Lean generator and literal-data checker.
- `src/research_20261225/`: the archived solver and validator scripts, logs, raw checkpoints, intermediate evidence, and code (see its README).
- `lean/SLRC_Extended.lean`: separately generated, uncompiled Lean certificate file.
- `paper/main.tex` and `paper/references.bib`: additive computational section, exact certificate table, attribution and updated coverage.

External data attribution: the Cinna Davis collection (contributors @aadrianvv for 43–54, @tomdif for 55–57, additional collection records for 81 and 84); MV2, Munim, Inc. for 65, 67, 79, 80, 82, 83 (CC BY 4.0; https://creativecommons.org/licenses/by/4.0/), with Ma family/seed, Poliakova rule and Callens predecessor credit. Each import is preserved separately from our own search results. The original repository MIT license does not supersede external source terms.

## Background

Let $v_1, \dots, v_n$ be distinct positive integer velocities and $s_1, \dots, s_n \in \mathbb{R}/\mathbb{Z}$ be arbitrary initial shifts. Define the maximum loneliness of a stationary runner at $0$ as
$$\gamma(\mathbf{v}; \mathbf{s}) := \max_{t \in [0, 1)} \min_{1 \le i \le n} \|s_i + v_i t\|,$$
where $\|x\| := \min_{k \in \mathbb{Z}} |x - k|$. The Shifted Lonely Runner Conjecture asserted that $\gamma(\mathbf{v}; \mathbf{s}) \ge \frac{1}{n+1}$ for all $(\mathbf{v}, \mathbf{s})$.

- **True** for $n \le 4$ (Alcantara, Criado, and Santos).
- **False** for $5 \le n \le 17$ (Blanco, Criado, and Santos, [arXiv:2603.24784](https://arxiv.org/abs/2603.24784)).
- **False** for $n \ge 95$ (Poliakova, [arXiv:2609.23952](https://arxiv.org/abs/2609.23952)).
- **This work:** **False for all $18 \le n \le 41$**, closing 24 of the 77 previously open cases ($[18, 94]$) via 22 explicit rational interval-cover certificates verified in Lean 4.19.0 with zero Mathlib dependencies, zero `sorry`, and zero extra axioms.

## Verified Certificates ($n = 18 \dots 41$)

| $n$ | Disproves | Speed Family | $\max_i v_i$ | Certified $\delta$ | $1/\delta$ | Intervals |
|---:|:---:|:---:|---:|---:|---:|---:|
| 18 | $[18]$ | consecutive | 18 | `13/250` | 19.2308 | 85 |
| 19 | $[19]$ | consecutive | 19 | `49/1000` | 20.4082 | 95 |
| 20 | $[20]$ | 5-smooth | 36 | `47/1000` | 21.2766 | 129 |
| 21 | $[21]$ | consecutive | 21 | `29/639` | 22.0345 | 114 |
| 22 | $[22, 23]$ | 7-smooth | 30 | `26/625` | 24.0385 | 155 |
| 24 | $[24]$ | 7-smooth | 35 | `79/2000` | 25.3165 | 169 |
| 25 | $[25, 26]$ | 7-smooth | 36 | `37/1000` | 27.0270 | 182 |
| 27 | $[27]$ | 7-smooth | 42 | `71/2000` | 28.1690 | 206 |
| 28 | $[28]$ | 7-smooth | 45 | `17/500` | 29.4118 | 235 |
| 29 | $[29]$ | 7-smooth | 48 | `33/1000` | 30.3030 | 242 |
| 30 | $[30]$ | 7-smooth | 60 | `4/125` | 31.2500 | 288 |
| 31 | $[31]$ | 7-smooth | 50 | `39/1250` | 32.0513 | 279 |
| 32 | $[32]$ | 7-smooth | 54 | `3/100` | 33.3333 | 303 |
| 33 | $[33]$ | 7-smooth | 56 | `73/2500` | 34.2466 | 352 |
| 34 | $[34]$ | 7-smooth | 60 | `57/2000` | 35.0877 | 370 |
| 35 | $[35]$ | 7-smooth | 63 | `11/400` | 36.3636 | 388 |
| 36 | $[36]$ | 7-smooth | 64 | `27/1000` | 37.0370 | 402 |
| 37 | $[37]$ | 7-smooth | 70 | `78529725/2996830208` | 38.1617 | 430 |
| 38 | $[38]$ | 7-smooth | 72 | `16/625` | 39.0625 | 468 |
| 39 | $[39]$ | 11-smooth | 60 | `10/407` | 40.7000 | 433 |
| 40 | $[40]$ | 11-smooth | 63 | `121/5000` | 41.3223 | 449 |
| 41 | $[41]$ | 11-smooth | 64 | `119/5000` | 42.0168 | 486 |

**Chaining note:** When a certificate for $n$ runners satisfies $\gamma(\mathbf{v}; \mathbf{s}) \le \delta < \frac{1}{m+1}$ with $m > n$, appending $m - n$ arbitrary distinct speeds preserves $\gamma \le \delta < \frac{1}{m+1}$, simultaneously disproving all $k \in [n, m]$. Thus our $n=22$ certificate also disproves $n=23$, and our $n=25$ certificate also disproves $n=26$.

## Repository Layout

- `data/certificates_18_to_41.json`: Consolidated exact rational witnesses $(\mathbf{v}, \mathbf{s}, \delta)$ for all 22 certificates covering $n \in [18, 41]$.
- `lean/SLRC_Verified.lean`: Standalone Lean 4.19.0 pure-kernel verification file (zero Mathlib, zero `sorry`, zero extra axioms).
- `src/exact_verifier.py`: Exact `fractions.Fraction` greedy interval-cover verifier and exact $\gamma(\mathbf{v}; \mathbf{s})$ evaluator.
- `src/verify_all.py`: One-command Python exact rational verification of all 24 cases.
- `src/gen_lean.py` and `src/build_lean.py`: Generates `lean/SLRC_Verified.lean` directly from `data/certificates_18_to_41.json`.
- `src/smooth_speeds.py`, `src/slp_polish.py`, `src/gpu_boxcar.py`, `src/gpu_hybrid_solver.py`: Search algorithms ($p$-smooth speed selection, GPU WalkSAT Folded-Boxcar global 1-opt, GPU Simultaneous Softmin-Hinge refinement, and Exact-SLP polishing).
- `paper/main.tex`, `paper/references.bib`, and `paper/main.pdf`: Manuscript describing the method and verified results.

## Quick Verification

### 1. Exact Rational Verification in Python (< 1 second, stdlib only)
```bash
python src/verify_all.py
```

### 2. Formal Verification in Lean 4.19.0 (zero Mathlib, zero `sorry`)
```bash
lean lean/SLRC_Verified.lean
```
Expected output: exit code `0`, every `SLRC.cert_*_valid` theorem reports `does not depend on any axioms`, and the master soundness theorem `SLRC.cert_sound_all_rat` depends only on `[propext, Quot.sound]`.

## License

MIT License (see `LICENSE`).
