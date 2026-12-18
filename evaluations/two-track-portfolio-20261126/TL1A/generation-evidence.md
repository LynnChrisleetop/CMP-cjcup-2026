# TL1A independent family expansion

The v13 roster represents alt80, fixed_2 and tail72. The archive screen contains one independent fold hypothesis and two within-family property hypotheses. Report gains in independent families separately from gains in candidate count.

| Archived attempt | Observed transition | Consequence for an additional pilot |
|---|---|---|
| RFD3 fixed dual motif | Four complete prototypes, one lineage-distinct representative through monomer. Own design RMSD 2.26 Å and Jaccard 0.71, strict best-pair 0.1746 versus fixed_2 0.5182. The shortened tail72 derivative became an independent prior. | A retained interface can survive refolding, but this route frequently revisits the same family. Compare a substantially different topology or placement and gate family novelty before complex inference. |
| BoltzGen single new face | Four sequences from two backbones. Each contacted only one anchor and three target residues, none entered monomer. | Use a complete trimer and require demonstrated distributed contacts, away from glycan and adjacent-protomer interference. Screen whole-binder approach geometry before consuming complex slots. |
| BoltzGen c25 | Four unique geometry+monomer successes from design_0 and design_3. One full-complex representative per family scored true zero. One lost the interface entirely, the other retained some contacts. | One archived alternative has been preregistered. A repeated full-complex failure favors changing the backbone/placement mechanism over screening related inverse-fold sequences. |
| BindCraft co-design | 1,800 s budget did not yield a completed native trajectory. The diagnostic intermediate had six normalized hard overlaps. | Run only with a measured budget that can complete one trajectory. Reject a trajectory intermediate as a design result. |
| RFD4 native sequence | Four normalized structures and native sequences. Geometry passed 0/4. | Reuse failure data. Repeating identical controls yields no new evidence. |

If the archive route stalls, compare at most two independent generation arms before expanding. A family-expansion arm can test a distinct backbone arrangement on a previously supported footprint. A separate alternative-geometry arm can test a different face using full-complex co-design, if complete native trajectory throughput is feasible. Prioritize acquiring models with independent topology or true contact-map differences and a viable complex pose. Each arm records generated, deduplicated, geometry-pass, monomer-pass, full-complex and independent-holdout counts. Pause if the same bottleneck repeats and alter only the implicated generation or placement condition.

Primary archive paths are `two-track-protocol-scaffold-20261125/TL1A/scaffold-arm-comparison.json`, `two-track-dual-glycan-20261126/TL1A/alternate/geometry.json`, `two-track-calibration-20261125/independent/TL1A/complex-observations.json`, and `tl1a-rfd4-confirmed-face-20261125/followup-final.json`.
