# TL1A V6 cross-validation decision
All three V5 sequences were evaluated with OF3 using 1024-row target MSA, full observed TL1A trimer ABC, binder D, seeds 42 and 43. All six structures and confidence/mapping files are saved and checksummed.
No sequence advances as a credible binder. Maximum binder-to-target chain-pair iPTM across all six predictions: 0.093976. Global iPTM includes target-target interfaces and must not be used as binder evidence.
The best-fold MPNN sequence has binder CA mean pLDDT 82.85–83.12, but target/binder directional mean PAE remains approximately 28–29 Angstrom. Fold confidence alone does not establish binding.
Target CA pLDDT is approximately 78–80 and trimer CA RMSD against 2RE9 is approximately 3.5–3.7 Angstrom. These predictions are not perfect target reconstructions; computational failure is not proof of experimental nonbinding.
Original84 AF2 independent control also failed: pLDDT 0.558819, iPTM 0.164368, normalized iPAE 0.912884. MPNN alone cannot explain the validation collapse.
Decision: retain V5 structures as negative computational controls; prioritize BoltzGen generation of new 80–100 aa backbones, full ABC target retained, followed by sequence design and independent OF3 cross-validation. Do not relax acceptance thresholds or merely extend the old trajectory.
BoltzGen pilot is generation + inverse folding only, not the full native ranking pipeline. No candidate is qualified by generation alone.
