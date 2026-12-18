# AMENDMENT-1 · G0 判据按骨架格式重述

{
  "id": "AMENDMENT-1",
  "written_at": "2026-11-28T03:10Z",
  "scope": "IL7RA r01 G0 scoring, both arms",
  "defect": "PREREGISTRATION.json G0 was specified in all-heavy-atom terms; RFdiffusion emits backbone-only structures (85 res = 340 heavy atoms), so an all-atom contact criterion returns zero interface for any valid design.",
  "correction": {
    "min_heavy_atom_distance_binder_receptor_A 2.2": "min_backbone_distance_binder_receptor_A 3.2",
    "interface_residue_heavy_atom_within_5.0A": "residue_contact_CA_CA_within_8.0A",
    "min_binder_interface_residues 8": "unchanged",
    "no_glycan_atom_within_A 3.0": "unchanged (NAG is all-atom)",
    "binder_length 70..90": "unchanged"
  },
  "justification": "Restates the same physical intent in the artefact's actual format; does not relax an outcome criterion. Side-chain clash checking deferred to G1 where an all-atom predicted complex exists.",
  "evidence": "r01 patch_A_d_0: binder=340 heavy atoms/85 res (4/res => backbone only); closest backbone pair 5.30 A; 94 backbone atom pairs within 8 A; binder centroid 5.57 A from hotspot B122 CA.",
  "binding": true
}
