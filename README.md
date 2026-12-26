# Exact Witnesses and Improved Bounds for the Shifted Lonely Runner Problem

Shreyas Narayanan, Prahalad Srikanthan, and Abhishek Sekar (equal first authorship).

[Manuscript](paper/main.pdf) · [LaTeX source](paper/main.tex) · [GPU Colab notebook](SLRC_GPU_Continuation.ipynb)

## Results

For $n$ distinct positive integer speeds $v_i$ and rational starting shifts $s_i$, the maximum loneliness is

$$\gamma(\mathbf v;\mathbf s) = \max_{t\in[0,1)} \min_i \|s_i+v_it\|,$$

where $\|x\|$ is the distance to the nearest integer. A shifted lonely runner counterexample has $\gamma<1/(n+1)$.

The 22 project witnesses cover all 24 sizes from $18$ through $41$. The certificates at $22$ and $25$ also cover $23$ and $26$ by appending distinct speeds. These sizes already had public counterexamples. Callens posted certificates for $18$–$38$ on October 31, 2026, and the Solved Conjectures collection curated by Cinna Davis published configurations through $57$ in November. [Callens preprint](https://doi.org/10.5281/zenodo.23842167) · [Davis collection](https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/)

**Sixteen project witnesses improve on the lowest exact $\gamma$ in the corresponding reference rows we checked.** At $n=29$, the reciprocal $1/\gamma$ rises from $30.1492$ to $30.8891$. At $31$, $33$, and $38$, the project witnesses also use lower maximum speeds than their lowest-radius references. At $41$, our witness has maximum speed $64$ and exact $\gamma=3801/160000$, and the Davis witness has maximum speed $120$.

## Verify the results

Run the rational checks with Python 3.9 or newer and its standard library.

```bash
python3 src/verify_all.py --compare
python3 src/continue_analysis.py --verify-only
```

The first command verifies the original strict bounds and confirms the exact maxima of the project and reference configurations using rational interval covers and attaining times. The second verifies the 27 bundled public witnesses from $42$ through $94$.

Replay the original strict upper-bound proofs in Lean 4.19.0.

```bash
lean lean/SLRC_Verified.lean
```

The certificate validity theorems are axiom-free. The rational soundness theorem uses `propext` and `Quot.sound`. The Lean file uses looser radii than the archived Python bounds in 12 records. Both sets of bounds satisfy the strict thresholds. Use `--lean-out` on the continuation script to generate standalone Lean certificates for any verified sizes in the requested range.

## Continue the search

The public certificates checked here cover $42$–$57$, $63$–$67$, and $79$–$84$. The remaining sizes in this inventory are **$58$–$62$, $68$–$78$, and $85$–$94$**. Poliakova's construction covers every $n\ge95$. [Later certificate sources](https://itsdavis.com/solved-conjectures/results/shifted-lonely-runner-counterexamples/source-check/) · [Poliakova](https://arxiv.org/abs/2609.23952)

The December 25, 2026 CPU pass tried all 26 remaining sizes. Its closest candidate reached $1/\gamma\approx58.112788$ at $n=58$ against a target above $59$. The recorded search used one compute thread at a 40% duty cycle. [Run log](results/local_43_to_94.aUqRRk/search.log)

The CPU search requires NumPy and SciPy. For CUDA, use the [standalone Colab notebook](SLRC_GPU_Continuation.ipynb) or add `--backend cuda` with a CUDA-enabled PyTorch installation. The search skips verified sizes and checkpoints each exact hit.

```bash
python3 src/continue_analysis.py --start 42 --end 94 --backend cpu \
  --grid 4096 --bins 1024 --sweeps 12 --trials 1 --p-max 11 --seed 42
```

## Files and attribution

| File | Purpose |
| --- | --- |
| [Project certificates](data/certificates_18_to_41.json) | Rational shifts, original bounds, and exact maxima with attaining times |
| [Reference certificates](data/reference_certificates_18_to_41.json) | Callens and Davis configurations used in the comparison |
| [Later public certificates](data/certificates_prior_42_to_94.json) | The 27 reverified public witnesses from $42$ through $94$ |
| [Exact verifier](src/exact_verifier.py) and [Lean generator](src/gen_lean.py) | Rational interval cover checking and standalone proof generation |

The project's code is under the [MIT License](LICENSE). Bundled reference and later witnesses retain their source links, attribution, and license in the data files.
