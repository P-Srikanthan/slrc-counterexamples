# Computational research archive, 25 December 2026

Snapshot through solver/validator iteration 12 (the final completed iteration at integration).
Original runs are kept in their original relative directory layout, including historical
Python/C++/Lean sources, checkpoint JSONs, logs and intermediate witness data. Binary
executables and Python caches are intentionally omitted. Checkpoint source strings and
provenance include prior browser recovery of the repository and external records;
they are historical experiment evidence, not a statement of current access or ownership.

The uploaded original repository is at commit d7c741cc468fefcb709464b2ff012b6a2d88daf9.
The checkpoint archive was originally produced before that actual checkout was accessible.
There are no completed iteration 8 or 9 checkpoints in the available workspace; they
have not been fabricated. The latest validator is
SLRC_VALIDATOR_CHECKPOINT_20261225T1240IST_12.json.

## Reproduction

From the repository root, run:

    python src/verify_all.py
    python src/verify_extension.py --all-audit

These are the supported reproducible exact checks for the new results. They do not
require the historical search dependencies.

The historical run directories contain the phase/velocity search, rational snapping,
SLP, set-cover, cycle and frozen-runner scripts, including C++ kernels. They preserve
inputs and outputs in the layout expected by many of the scripts. They are research
scripts rather than a supported end-to-end pipeline: some use old absolute paths,
network-source recovery, workspace/Library-specific IDs, GPU support, C++ binaries,
or earlier scripts' generated outputs. Run only after reviewing their requirements
and adapting the environment. The checkpoints embed reproduction sources as well.
The original recovered solver source copy includes the docstring correction used
during the searches. The original uploaded work is not replaced by the archived
baseline copies.

The strict positive records in the main data directory are a separate curated
dataset. Trial candidates, equality configurations, failed thresholds, finite
exclusions, numerical improvements and imports in this archive must not be
mistaken for newly proven dimensions. The latest audit has 3647 deduplicated target
records, 148 strict passes and 3499 rejects; 26 distinct verified target dimensions.
There is no global infeasibility certificate for any remaining dimension.

Attributions and URLs in the archived checkpoints are retained. The external MV2,
Munim, Inc. data are attributed under CC BY 4.0; see main README for links. Other
public-source data are attributed per record. Source materials retain original
terms; the repository MIT license does not relicense third-party material.
