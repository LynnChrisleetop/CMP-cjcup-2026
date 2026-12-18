# TL1A replacement panel

Only the original interface segments provide binder coordinates. The other 63 or 68 positions are design insertions. The initial generator check uses binder backbone atoms against the full target heavy atoms because inverse-folded CIFs carry coincident placeholder side-chain coordinates. Full-atom checks remain mandatory on both ESMFold2 models. Generated scaffolds must have at least 2 Å fitted binder C-alpha RMSD relative to the parent. The internal ipSAE10 advance cutoff is 0.50.

All six generation outputs differ from R60K (fitted binder C-alpha RMSD 5.57–7.08 Å). At a 2 Å fitted RMSD cutoff, the three wide-anchor results group together, and two core-anchor results group together. This yields about three structurally distinct groups, below the requested 4–6 independent scaffolds. The six sampled structures must not be counted as six independent scaffolds.

First four ESMFold2 models share the same target MSA hash as controls. Each has target–binder PAE >=10 Å for all pairs in both directions, despite 47–103 C-alpha pairs within 10 Å. Binder pLDDT is 56.6–66.5 and independently fitted binder C-alpha RMSD to design is 5.3–14.2 Å. Target–target ipSAE10 remains around 0.80. Supplemental panel now screens monomer-fold confidence and recovery before full-complex inference, keeping the original full-complex protocol.
