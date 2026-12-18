# TL1A archive cohort

The v13 roster contains six sequences from three design families. The archive cohort tested one new-family hypothesis and two property hypotheses on the current full-target inference regimen. Eleven complex predictions completed. None of the three candidates cleared every preregistered gate.

| Candidate | New screen | Decision |
|---|---|---|
| c25 design_3_0 | ipSAE_min 0.000, own-design RMSD 22.45 Å and contact Jaccard 0.017 | Stopped before holdout. This repeats the same broad failure stage as the design_3_1 sibling despite geometry and monomer evidence. The original design scaffold is structurally distinct but its target footprint overlaps the existing three draft-family models. |
| A11E/A14R | ipSAE_min 0.5538 vs fixed_2 0.6194; total hydrophobic exposure −2.69 pp, largest residue surface patch +144.72 Å²; own-reference RMSD 3.11 Å | Stopped before holdout on score, patch, and RMSD thresholds. |
| alt80 L78N | Paired best-min score deltas +0.00317, −0.00129, +0.00813; all poses retained without hard overlap | Stopped after the second holdout. Total hydrophobic exposure decreased by 2.09, 1.50 and 1.78 percentage points, while the largest residue surface patch changed −50.91, −125.95 and +69.92 Å². The last model's maximum connected atomic patch also grew under 5 and 6 Å connectivity. N133 reference graft compatibility held in all three structures. |

The archive checks produced no additions to the draft and no new family. The next generation cohort is preregistered in `independent/plan.json`; its stage counts will be recorded with actual generated artifacts. Screening is limited to one representative from each arm. No submission was uploaded or sent.
