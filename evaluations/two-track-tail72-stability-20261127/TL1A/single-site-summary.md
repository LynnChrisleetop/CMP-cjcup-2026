# TL1A tail72 Lys54 paired repair

The Tyr117 sidechain and tail72 residue 54 were examined across six archived native complexes. Backbone torsions at Lys54 were consistent across hard-overlap and clear examples. The recurrent native hard pair involved the binder Cβ and receptor Tyr117 OH. Removing all residue-54 atoms beyond the backbone cleared both archived hard pairs and preserved 47/49 and 45/46 nearby residue contacts at seeds 112 and 119. An alanine-style deletion retained Cβ and both hard pairs. These tests used fixed coordinates and motivated a sequence-only comparison.

| Sequence | Monomer pLDDT | Seed 123 result | First holdout |
|---|---:|---|---|
| K54G | 72.38 | Pose retained and the original site was clear, but best-chain-pair ipSAE_min decreased 0.307 from native tail72. A different Tyr56 O–Glu51 O backbone collision measured 0.927 Å. | Stopped after screen |
| K54Q | 74.36 | Best-chain-pair ipSAE_min 0.56595 vs native 0.58098 and fixed_2 0.52181. No hard overlaps. | Seed 124 scored 0.57038 vs native 0.56758 and fixed_2 0.57292. The original Lys54 site was clear, but Arg30 NH1–Tyr117 OH overlapped at 1.432 Å. |

Both native paired controls had no hard overlap in seeds 123 and 124. Neither change established that the recurrent native clash was repaired under resampling. K54Q retained the design pose in both predictions. It retained or slightly reduced the residue-level surface patch, while the atomic patch grew at all three radii in seed 123 and shrank in seed 124. Seed 125 was not triggered. No design advanced to the local draft.

The independently recorded dual-site comparison uses the K54Q background and varies Arg30 once, with native tail72, fixed_2 and single K54Q controls in each used seed.
