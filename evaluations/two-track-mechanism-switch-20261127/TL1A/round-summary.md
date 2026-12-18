# TL1A mechanism-switch round

Both TL1A arms reached a verified terminal state. No new candidate met its preregistered gate and no TL1A candidate entered a holdout.

| Route | Actual funnel | Evidence at the stop |
|---|---|---|
| RFD3 interface conditioning | 4 raw, 3 geometry passes, 2 inverse-folded representatives, 2 monomer passes, 2 full evaluations plus matched fixed_2 | Coverage88 scored 0 with 23.23 Å own-design RMSD. Polar88 scored 0.103 with 29.56 Å own-design RMSD, zero contact overlap with its design, and four hard overlaps. The latter's two directional PAE summaries support some contacts on a different single protomer. |
| Native full-assembly BindCraft | 1 completed native 60-step trajectory, 1 geometry screen, 0 monomers, 0 full ESMFold2 evaluations | Native AF2 binder pLDDT 52.0 and 12 raw heavy-atom overlaps below 1.5 Å. Full-target normalization produced 17, including binder Trp23 Cα to target Ser116 O. A sidechain-only rescue cannot remove the normalized main-chain pair. |

BindCraft used the verified four real AF2 chain identities. The 36 logits and 18 soft steps used one model, and the six hard steps used five models through the native schedule. The trajectory took 2,668 s. Intermediate exports remain archived separately from the native final.

The RFD3 trial reached foldability and still lost its designed complex placement. Assembly co-design reached neither acceptable binder confidence nor clash-free geometry. Those are distinct stop reasons. The current shortlist and local draft were retained.
