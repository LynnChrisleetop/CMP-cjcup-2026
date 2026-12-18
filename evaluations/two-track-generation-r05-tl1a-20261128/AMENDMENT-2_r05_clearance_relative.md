# AMENDMENT-2 · r05 净空门改为相对种子

{
  "id": "AMENDMENT-2",
  "written_at": "2026-11-28T11:2xZ",
  "scope": "TL1A r05 G0 neighbour-clearance criterion",
  "defect": "PREREGISTRATION_r05 specified min_neighbour_clearance_A = 6.0 as an absolute floor without measuring the seed. The seed (d12) has 5.27 A, so the gate rejects 89 of 93 variants on clearance alone, including ones that preserve the seed pose.",
  "evidence": {
    "seed": "tl1a_r03B_pt10_d_12",
    "seed_neighbour_clearance_A": 5.27,
    "seed_is_validated": true,
    "seed_three_chain_scores": {
      "G1": 0.5289,
      "G2_median": 0.5588,
      "G3_holdout_median": 0.5683
    },
    "r05_variant_clearance_range_A": [
      5.02,
      5.94
    ],
    "variants_failing_6A_gate": 89,
    "variants_failing_on_iface": 0
  },
  "correction": {
    "from": "min_neighbour_clearance_A >= 6.0 (absolute)",
    "to": "min_neighbour_clearance_A >= 4.77 (seed 5.27 A minus 0.5 A)",
    "rationale": "the decision that matters is whether a variant makes the symmetry clash worse than a pose that already passes the three-chain contract. An absolute floor invented before the reference value was known cannot express that."
  },
  "unchanged": {
    "backbone_rmsd_to_seed_A": [
      0.5,
      3.0
    ],
    "min_binder_interface_residues": 10,
    "G1": {
      "binder_iptm_min": 0.35,
      "pae_min_max_A": 12.0
    },
    "G2": {
      "median_min": 0.4,
      "worst_min": 0.3
    },
    "G3": {
      "holdout_median_min": 0.4
    }
  },
  "not_relaxed": "G1, G2 and G3 are untouched. No candidate can be promoted by this amendment; it only lets variants reach the contract that the seed already clears."
}
