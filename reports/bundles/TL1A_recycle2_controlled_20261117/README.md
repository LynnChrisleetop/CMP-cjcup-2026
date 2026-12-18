# Controlled TL1A recycle-count experiment
Baseline: a100-pilot-20261117T132915. Only scientific configuration change: num_recycles_design 1 -> 2.
Same source, target assembly, hotspots, lengths, weights, loss weights and filters. Replay the two observed baseline seed/length pairs in order.
This tests whether an extra model recycle helps; no guarantee of improved folding or binding. Original seed/length draws are replaced in memory after source hash verification. Global RNG-dependent behavior and GPU arithmetic are not guaranteed bitwise identical.
Hard limit: 2 attempts, 2-hour design timeout. Final trajectory-count display corrected to the actual attempt count. Upstream source files untouched.
