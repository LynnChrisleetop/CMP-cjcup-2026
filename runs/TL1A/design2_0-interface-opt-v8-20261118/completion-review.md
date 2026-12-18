# design_2_0 focused audit and interface optimization
## Decision
Primary computational lead: d20_v8_03; secondary: d20_v8_04. Neither is qualified for submission on the current cross-model evidence. OF3 confidence is not measured binding affinity. Keep the original parent and all raw predictions.
## Input and validation audit
The exact binder sequence and three identical 164-residue target sequences match across original OF3 and AF2 requests. No truncation or sequence swap was detected.
Original AF2 used monomer weights, a target template and query-only MSA; OF3 used real 1024-row target MSA without a target template. These are materially different experiments.
The isolated validation scripts now preserve physical four-chain identity, report binder-specific iPTM separately from global trimer-dominated iPTM, report PAE in Angstroms, and finish both AF2 models without early rejection. Correcting chain identities did not rescue AF2 binding.
Removing OF3 target MSA destroys target confidence and structure (pLDDT 35–37; RMSD 19–20 A); this ablation cannot isolate binder failure. Custom 128-row AF2 feature-injection tests were diagnostic only, not a validated standard ColabFold MSA pipeline.
The original AF2 and OF3 binder folds agree at 0.35 A intrinsic CA RMSD, while their docking locations differ. Thus a plausible binder fold is not evidence of a reproducible interface.
## Optimization
Parent OF3 interface was aligned to experimental 2RE9; local interface CA RMSD was 1.16 A. Eight severe transferred clashes involved target sidechains. Fixed-backbone, fixed-sequence repacking removed all eight.
SolubleMPNN sampled only 17 interface positions. Noninterface sequence was fixed; each selected variant had at most four changes. Four variants were tested with OF3 and two AF2 multimer models, without relaxing filters.
| Candidate | OF3 seeds | Best target–binder chain-pair iPTM range | Outcome |
|---|---:|---:|---|
| Parent design_2_0 | 4 | 0.586–0.639 | Retained control |
| d20_v8_01 | 2 | 0.078 | Reject |
| d20_v8_02 | 2 | 0.081–0.085 | Reject |
| d20_v8_03 | 4 | 0.731–0.739 | Primary OF3 lead |
| d20_v8_04 | 4 | 0.704–0.728 | Secondary OF3 lead |
| Single E14K | 2 | 0.636–0.655 | Partial gain, below combined variant |

v8_03 mutations: E14K/Q35L/H41K/R42E. Binder CA pLDDT 90.14–90.28; initial two-seed target-aligned binder pose RMSD 0.44 A.
v8_04 mutations: E14K/H41K/R42E/R45E. Binder CA pLDDT 89.35–89.76; initial two-seed pose RMSD 0.51 A.
The single-mutation test suggests E14K contributes but does not account for the full combined gain; this is an in-model observation, not proven causal affinity improvement.
v8_03 seed42 had one raw heavy-atom contact below 1.5 A. Sidechain-only repacking removed it (nearest distance 2.78 A) with zero CA displacement and unchanged sequence. The refined structure is derived from the OF3 geometry, not an independently determined complex. Original confidence values apply to the raw prediction.
## Cross-model limitation
AF2 physical-four-chain, query-only multimer validation remains weak for v8_03 (binder-group iPTM 0.117/0.138, binder pLDDT 51.9/59.0) and v8_04 (0.115/0.136). Global iPTM around 0.75 must not be called binder support.
Boltz2 parent two-sample binder-specific iPTM is 0.229/0.230, with interface PAE around 25.9 A. Target-templated Boltz2 is a third-model-family check, not an experimental assay.
Top-two Boltz2 results are recorded in Boltz2-comparison.json after completion.
## Files and reproducibility
OF3-comparison.csv and completion-review.json contain all evaluated sequences/seeds and cross-model scores. selection.json preserves mutations and full sequences. Raw OF3 results remain in sibling of3-design2_0-* run directories. AF2 inputs, scripts, PDB/NPZ outputs and logs remain in af2_multimer_physical4. Refinement output is refine_v8_03/sidechain_refined.pdb.
Boltz2 input conversion was repaired to preserve mmCIF polymer entity/sequence metadata, rather than exporting coordinates alone. Mutated binder sidechain coordinates were removed, target coordinates preserved, and all four sequences/lengths checked before rerunning.
## Next decision
Prioritize v8_03 only as a computational lead. Do not expand this sequence family solely to maximize OF3 scores while independent models remain weak. A validated standard AF2-Multimer target-MSA workflow or experimental binding measurement is needed to resolve remaining model disagreement; the custom MSA diagnostic is not a substitute.

## Final Boltz2 results
d20_v8_03: binder iPTM [0.24406269192695618, 0.2386428415775299]; interface PAE A [25.020687103271484, 25.035057067871094]; binder-to-target ipSAE [0.0, 0.0].
d20_v8_04: binder iPTM [0.1461326777935028, 0.15664957463741302]; interface PAE A [27.537649154663086, 27.416095733642578]; binder-to-target ipSAE [0.0, 0.0].
Both designs completed two samples each. This does not provide independent interface support. Final decision: retain v8_03/v8_04 as OF3 leads only, qualified count zero.


## 2026-11-18 标准 MSA 复核更新
后续原生ColabFold/AF2-Multimer目标MSA验证已支持v8_03界面。此前query-only结果不能代表标准MSA验证结论。详见 ../af2-standard-msa-v9-20261118/completion-review.md。原始结果保留供追溯。
