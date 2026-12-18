# V7 helical80 pilot
V6 generated four backbones. Two have severe clashes. The other two fail OF3 (two seeds each), AF2 IFold-sequence validation, and a ten-sequence native/SolubleMPNN controlled comparison. Zero qualified candidates. Stop expanding these V6 backbones.
Engineering hypothesis for V7: impose a different fold family to escape the immunoglobulin-like V6 sequence/structure regime. Use fixed 80 residues with H22-U7-H22-U7-H22 secondary-structure conditioning, disable disulfide conditioning, and avoid C in inverse folding. Secondary-structure conditioning is a hypothesis, not proof that the generated fold will comply.
Generate four backbones with the diverse checkpoint only; both V6 adherence-checkpoint designs had severe backbone collisions, a small-sample observation rather than a validated checkpoint ranking.
Keep the full observed target trimer and the same verified hotspot indices 71/122/148. Use native PyTorch kernels, single-sample batches, L4 GPU1, two IFold sequences per backbone.
All outputs are provisional until geometry, fold compliance, independent complex prediction and developability checks. Preserve failures; do not loosen acceptance thresholds.
