# TL1A portfolio round

The v13 local draft remains at six sequences from three design families. This round evaluated six distinct sequences. It produced 13 complete complex predictions including same-seed controls, plus three fresh single-chain predictions. No new candidate met the respective locked thresholds.

| Route | Actual transition | Limiting evidence |
|---|---|---|
| Existing archive | 3 candidates, 11 complexes with controls | c25 design_3_0 scored 0.000 and shifted 22.45 Å from its own design. A11E/A14R failed the initial shape, score and maximum-patch requirements. L78N retained pose and lowered total surface hydrophobic exposure in three seeds, but its largest residue-level patch grew 69.92 Å² in the second holdout. |
| Four untemplated RFD3 prototypes | 4 raw, 2 geometry-qualified, 1 inverse-folded family representative, 1 single-chain pass, 1 complex plus comparator | Shared84 monomer 76.26 pLDDT and 0.568 Å. Full complex pose retained at 2.845 Å and Jaccard 0.634, while best-min score was 0.0134 against 0.5705 for fixed_2. The interface lacks directional PAE support even at the retained pose. |
| Alternate72 fixed-backbone diagnosis and native sequence | 1 raw geometry failure, 1 native sequence tested with a diagnostic pose reference, 0 single-chain passes | Separate repacking of Lys62 or Ile65 each left a hard overlap. Joint repacking cleared all three and retained 23/25 contacts without main-chain motion. Native sequence gave 44.46 pLDDT and 8.10 Å in a fresh sequence-only monomer prediction. |
| Alternate72 fixed-interface inverse rescue | 8 inverse samples, 8 unique qualifying, 1 sequence chosen, 0 single-chain passes | Locked 15 interface positions and the backbone. The untemplated monomer improved to 66.54 pLDDT and 1.790 Å, still below the locked pLDDT minimum 70. Full-complex slots were not used for either Alternate72 sequence. |

The archive results isolate a reproducible relative surface effect for L78N, with direction-dependent maximum-patch behavior. The alternate-face results isolate a geometry-feasible placement hypothesis and a sequence-dependent fold recovery, with model confidence still insufficient to enter full-complex validation. The shared-face result isolates cross-chain confidence as a separate bottleneck after pose recovery. The two new designs cannot fill open roster slots on this evidence.

Raw structures, prediction confidences, screen and holdout decisions, rotamer and glycan diagnostics, protocols and evaluation proposals are retained beneath this directory. Both contest drafts remain unsubmitted.
