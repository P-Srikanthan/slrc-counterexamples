# The Cure to the Loneliness Epidemic: Making the Shifted Lonely Runner Less Lonely for $18 \le n \le 41$

**Authors:** Shreyas Narayanan\*, Prahalad Srikanthan\*, Abhishek Sekar\* (*equal first authorship*)

This repository contains formally verified counterexamples to the Shifted Lonely Runner Conjecture (sLRC) for all 24 consecutive dimensions $n = 18, 19, \dots, 41$, together with the search code, exact rational verifier, Lean 4.19.0 pure-kernel formalization, and accompanying manuscript.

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
