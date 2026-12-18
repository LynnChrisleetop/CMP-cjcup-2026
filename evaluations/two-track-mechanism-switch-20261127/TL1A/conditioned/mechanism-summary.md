# TL1A interfacial conditioning trial

This trial compared RFD3 interface coverage conditioning with coverage plus three acceptor annotations. Both arms used the complete TL1A trimer, independent 76- and 88-residue draws, and no inherited binder motif. The 88-residue representatives passed geometry and fresh monomer prediction. Core alignment found that they occupied different relative poses, so the two sampled outputs do not isolate the causal effect of the extra acceptor condition.

| Condition | Raw prototypes | Geometry passes | Fresh monomer | Complete-trimer ESMFold2 seed 103 |
|---|---:|---:|---|---|
| Coverage | 2 | 1 | pLDDT 79.12, design Cα RMSD 0.674 Å | Best-chain-pair ipSAE_min 0.000, own-design RMSD 23.23 Å, Jaccard 0.176, one hard overlap |
| Coverage plus polar | 2 | 2 | pLDDT 77.13, design Cα RMSD 0.898 Å | Best-chain-pair ipSAE_min 0.1028, own-design RMSD 29.56 Å, Jaccard 0, four hard overlaps |

Matched fixed_2 scored 0.5175. The coverage representative had no actual contact pair supported at PAE below 10 Å. The polar representative had 42/55 and 43/55 supported directional contacts on a single protomer, but this interface was displaced from the designed two-protomer placement. Neither candidate reached holdout. The shared draft was not updated.

The evidence supports changing the coupling between fold and assembly placement. A separately preregistered full-assembly AF2-Multimer co-design trajectory tests that mechanism. Completion of a native trajectory is required before its geometry audit or ESMFold2 evaluation.
