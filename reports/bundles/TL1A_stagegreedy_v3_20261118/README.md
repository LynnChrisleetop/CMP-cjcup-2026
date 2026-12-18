# Stage retention and parent-preserving greedy experiment
Seed 987751; binder 72 aa; full 3-chain TL1A target; recycle count 2.
Capture lowest-loss and highest-binder-confidence auxiliary structures after each gradient stage.
These snapshots are not exact optimizer resume states; relaxed representations require discrete validation.
Before greedy search, deduplicate and rescore all retained sequences using fixed first two design models,
dropout off, hard sequence, same recycle count. Select minimum loss and clear incomparable stage best.
Keep parent versus 4 mutations per round; maximum 30 rounds, stop after 10 nonimproving rounds.
No filter thresholds changed. Six-hour design protection, not an expected duration.
All code changes are per-process monkey patches; installed BindCraft and ColabDesign remain unchanged.
OpenFold3 single-sequence cross-check of previous 72 aa result is recorded separately.

Downstream primary PDB contains only model 1; stage exports retain ensemble and individual model files. Ensemble mean is used for greedy loss and confidence.

V3 permits only the two audited helper hashes differing by one MPNN_AF2 print, and locks ColabDesign design.py/utils.py hashes.
