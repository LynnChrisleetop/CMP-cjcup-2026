# TL1A paired variant expansion

Three seed-112 monomers passed. All three variants then retained their archived own-design pose in the complete trimer. Six complex predictions were completed, including the three same-seed parents, and all three variants fell short of the frozen property lane.

| Variant | Δ best-chain-pair minimum | Δ exposed hydrophobic SASA | Δ maximum residue-level patch | Raw overlap and decision |
|---|---:|---:|---:|---|
| fixed_2 A15E | −0.02071 | −1.35 pp | +8.74 Å² | None. Score tolerance and residue patch gates failed. |
| tail72 A48E | +0.00497 | −1.32 pp | −81.93 Å² | A:Tyr117 OH to binder Lys54 CB, 1.134 Å. The matched native parent has the same pair at 0.848 Å. |
| alt80 A30E | +0.00886 | −1.57 pp | −7.49 Å² | A:Tyr117 OH to binder Lys53 backbone O, 1.413 Å. The matched native parent has no pair below 1.5 Å. |

The preregistered holds 113 and 114 were not triggered. The matched target-only Tyr117 re-pack shows a plausible sidechain sampling mechanism for the tail72 overlap while keeping all backbone coordinates and both sequences fixed. It removes the two hard overlaps, with global minimum distances 2.431 Å for the parent and 2.425 Å for the variant. Each retained 6/9 near-protomer residue contacts. This is a diagnostic beside the raw gate and provides no retrospective pass. In the alt80 variant, the residual global minimum after the same diagnostic was only 1.516 Å. The tail72 variant's largest connected atomic patch changed by +3.62, −12.08 and −123.18 Å² at the three specified radii.

A separate no-initialization paired seed-119 diagnostic completed. Tail72 A48E scored 0.61561 versus its parent at 0.61352, and retained pose at 1.713 Å with Jaccard 0.864. Overall hydrophobic exposure and residue-level maximum patch decreased 0.835 pp and 42.78 Å². The maximum atomic patch again increased at 4 Å and decreased at 5 and 6 Å. The native parent reproduced the Lys54 Cβ to Tyr117 OH overlap at 1.156 Å on the same physical protomer. In A48E the same interface site contained three Lys54 Cγ overlaps with the Tyr117 sidechain at 1.436–1.497 Å. The raw gate still failed. The original seed-112 record remains failed. The v13 local draft remains unchanged.
