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

V4 hypothesis: stage-final continuation may discard useful optimization states. Capture parameters, optimizer state and options BEFORE each gradient evaluation; select the state aligned with lowest-loss aux; restore it at each gradient-stage boundary. Keep iteration accounting monotonic and do not rewind RNG. This is not a bit-exact restart checkpoint.
All target, seed, length, weights, recycle counts, final filters and greedy search settings unchanged from V3.
Aux NPZ now includes full PAE in Angstrom and pLDDT in [0,1].

V4 also excludes primary-model CA clashes before initial greedy selection and before mutant acceptance. Per-model clash counts are recorded. Primary-model 2.5A CA clash definition matches native downstream filtering; final AF2/Rosetta thresholds unchanged. This is a combined optimization experiment, not a single-factor causal comparison.
