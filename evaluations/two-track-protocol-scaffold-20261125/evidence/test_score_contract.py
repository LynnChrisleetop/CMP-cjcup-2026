"""Exercise analytically known cases against the exact scorer used by local review."""
import csv
import hashlib
import json
import math
import warnings
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser

from strict_score import PROJECT, BRIDGE, score_pae, legacy_scores

HERE = Path(__file__).resolve().parent
PRIOR = PROJECT / "evaluations/two-track-motif-epitope-20261125/evidence/diagnostics"
TL1A = (("A", 180), ("B", 180), ("C", 180), ("D", 80))
IL7RA = (("A", 219), ("D", 60))
AGGREGATES = ("best_pair_min", "worst_pair_min", "merged_min")

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def equal(observed, expected, atol=1e-12):
    assert set(expected).issubset(observed)
    for key, answer in expected.items():
        assert math.isclose(observed[key], answer, rel_tol=0, abs_tol=atol), (key, observed[key], answer)

def rejects(name, matrix, track, chains, expected, token_chains=None):
    try:
        score_pae(matrix, track, chains, token_chains)
    except ValueError as error:
        assert str(error) == expected, (name, str(error))
    else:
        raise AssertionError(f"{name}: invalid input accepted")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            legacy_scores(matrix, track)
        legacy = "accepted_invalid_input_or_had_no_chain_metadata"
    except (IndexError, ValueError, TypeError):
        legacy = "rejected_invalid_input"
    return dict(name=name, verdict="pass", rejection=expected, legacy_behavior=legacy)

def synthetic():
    cases = []
    matrix = np.full((620, 620), 10.0, dtype=np.float64)
    matrix[5, 540], matrix[541, 5] = 1, 2
    matrix[185, 542], matrix[543, 185] = 4, 1
    observed = score_pae(matrix, "TL1A", TL1A, TL1A)
    reference = dict(A_to_D=0.5, D_to_A=0.2, AD_min=0.2, B_to_D=1/17, D_to_B=0.5,
                     BD_min=1/17, C_to_D=0, D_to_C=0, CD_min=0,
                     best_pair_min=0.2, worst_pair_min=0, merged_min=0.5)
    equal(observed, reference)
    cases.append(dict(name="TL1A_asymmetric_with_distinct_aggregates", verdict="pass", expected=reference,
                      observed=observed))
    transposed = score_pae(matrix.T, "TL1A", TL1A)
    equal(transposed, {key: observed[key] for key in AGGREGATES})
    for chain in "ABC":
        equal(transposed, {f"{chain}_to_D": observed[f"D_to_{chain}"], f"D_to_{chain}": observed[f"{chain}_to_D"]})
    cases.append(dict(name="transpose_swaps_directions_not_minima", verdict="pass", observed=transposed))
    for permutation, name in (("BCA", "C3_cycle"), ("ACB", "B_C_swap")):
        idx = np.concatenate([np.arange("ABC".index(k) * 180, ("ABC".index(k)+1)*180) for k in permutation] +
                             [np.arange(540, 620)])
        permuted = score_pae(matrix[np.ix_(idx, idx)], "TL1A", TL1A)
        equal(permuted, {key: observed[key] for key in AGGREGATES})
        for dest, src in zip("ABC", permutation):
            equal(permuted, {f"{dest}_to_D": observed[f"{src}_to_D"], f"D_to_{dest}": observed[f"D_to_{src}"],
                             f"{dest}D_min": observed[f"{src}D_min"]})
        cases.append(dict(name=name, verdict="pass", observed=permuted))
    boundary = np.full((279, 279), 10.0, dtype=np.float64)
    result = score_pae(boundary, "IL7RA", IL7RA)
    equal(result, {k: 0.0 for k in result})
    cases.append(dict(name="exactly_10_angstrom_no_support", verdict="pass", observed=result))
    boundary[219, 0] = np.nextafter(10.0, -np.inf)
    boundary[1, 220] = np.nextafter(10.0, np.inf)
    result = score_pae(boundary, "IL7RA", IL7RA)
    near = 1 / (1 + boundary[219, 0] ** 2)
    equal(result, dict(A_to_D=0.0, D_to_A=near, best_pair_min=0.0, worst_pair_min=0.0, merged_min=0.0))
    cases.append(dict(name="just_below_10_admitted_just_above_10_excluded", verdict="pass", observed=result))
    boundary[1, 220] = np.nextafter(10.0, -np.inf)
    result = score_pae(boundary, "IL7RA", IL7RA)
    equal(result, dict(A_to_D=near, D_to_A=near, best_pair_min=near, worst_pair_min=near, merged_min=near))
    cases.append(dict(name="IL7RA_pair_and_merged_identical", verdict="pass", observed=result))
    dense = np.full((279, 279), 20.0)
    dense[4, 220:247] = 2
    dense[220, 4] = 0
    d0 = max(1, 1.24 * (27-15) ** (1/3) - 1.8)
    known = 1 / (1 + (2/d0) ** 2)
    result = score_pae(dense, "IL7RA", IL7RA)
    equal(result, dict(A_to_D=known, D_to_A=1.0, best_pair_min=known))
    cases.append(dict(name="per_row_d0_uses_observed_pae_support", verdict="pass", observed=result))
    bad = matrix.copy()
    bad[4,540] = np.nan
    negative = matrix.copy()
    negative[4,540] = -0.1
    swapped = (TL1A[0], TL1A[2], TL1A[1], TL1A[3])
    cases.extend([
        rejects("rectangular_PAE", matrix[:-1, :], "TL1A", TL1A, "pae_dimensions_do_not_match_coordinate_chains"),
        rejects("short_square_PAE", matrix[:-1, :-1], "TL1A", TL1A, "pae_dimensions_do_not_match_coordinate_chains"),
        rejects("oversized_square_PAE", np.pad(matrix, ((0,1),(0,1))), "TL1A", TL1A,
                "pae_dimensions_do_not_match_coordinate_chains"),
        rejects("batched_PAE_is_not_a_single_sample", matrix[None, :, :], "TL1A", TL1A,
                "pae_dimensions_do_not_match_coordinate_chains"),
        rejects("NaN_in_PAE", bad, "TL1A", TL1A, "pae_must_be_finite_nonnegative_numeric"),
        rejects("negative_PAE", negative, "TL1A", TL1A, "pae_must_be_finite_nonnegative_numeric"),
        rejects("unknown_track", matrix, "TLIA", TL1A, "unknown_track"),
        rejects("wrong_coordinate_chain_order", matrix, "TL1A", swapped, "unexpected_target_chain_order_or_length"),
        rejects("predictor_vs_coordinate_chain_order", matrix, "TL1A", TL1A, "predictor_token_chain_order_mismatch", swapped),
        rejects("wrong_binder_chain", matrix, "TL1A", TL1A[:-1]+(("E",80),), "unexpected_binder_chain_or_length"),
    ])
    return cases

def historical():
    parser = PDBParser(QUIET=True)
    report = []
    for row in rows(PRIOR / "regression-summary.tsv"):
        result_path = PROJECT / row["path"]
        prior_meta = json.loads(result_path.read_text())
        folder = result_path.parent
        pdb = folder / "model.pdb"
        native = folder / "confidence-native.npz"
        chains = tuple((c.id, sum("CA" in residue for residue in c)) for c in parser.get_structure("archive", pdb)[0])
        track = "TL1A" if len(chains) == 4 else "IL7RA"
        with np.load(native, allow_pickle=False) as obj:
            actual = score_pae(obj["pae_angstrom"], track, chains)
        diagnostic = PRIOR/"archival-proxy-regression"/f'{row["candidate"]}-s{row["seed"]}'/"ipsae2.tsv"
        expected = {}
        for pair in rows(diagnostic):
            one, two = pair["chn1"], pair["chn2"]
            if two == "D" and one in "ABC":
                expected[f"{one}_to_D"] = float(pair["ipsae12"])
                expected[f"D_to_{one}"] = float(pair["ipsae21"])
                expected[f"{one}D_min"] = min(expected[f"{one}_to_D"], expected[f"D_to_{one}"])
            if two == "D" and one == "A+B+C":
                expected["merged_min"] = min(float(pair["ipsae12"]), float(pair["ipsae21"]))
        minima = [v for k, v in expected.items() if len(k)==6 and k.endswith("D_min")]
        expected["best_pair_min"], expected["worst_pair_min"] = max(minima), min(minima)
        equal(actual, expected, atol=6e-7)
        equal(actual, {"best_pair_min": float(row["old_local_best_pair_min"])}, atol=1e-12)
        prior_max = prior_meta.get("ipSAE", {}).get("10")
        report.append(dict(candidate=row["candidate"], track=track, seed=int(row["seed"]), chain_order=chains,
                           source=row["path"], model_SHA256=sha(pdb), raw_PAE_SHA256=sha(native),
                           ipsae2_report_SHA256=sha(diagnostic), comparator="archived IPSAE2 v0.1.11 output",
                           directions_and_aggregates=actual, old_producer_max_rounded=prior_max,
                           old_max_minus_verified_min=None if prior_max is None else round(float(prior_max)-actual["best_pair_min"],6)))
    assert len(report)==9
    return report

def main():
    raw = synthetic()
    archive = historical()
    report = dict(state="pass", synthetic=raw, synthetic_cases=len(raw), historical_fixtures=archive,
                  historical_cases=len(archive), scorer_SHA256=sha(BRIDGE/"review.py"),
                  adapter_SHA256=sha(HERE/"strict_score.py"),
                  limitations=["Archived raw arrays contain no self-certifying per-axis token labels.",
                               "Independent check reuses fixed IPSAE2 comparator outputs from the pinned earlier run.",
                               "Primary local score is directional minimum. Old result.json['ipSAE'] may contain direction maximum.",
                               "Official scoring configuration and three-chain aggregation remain unverified."])
    (HERE/"score-contract-report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"state":"pass", "synthetic":len(raw), "historical":len(archive)}))

if __name__ == "__main__":
    main()
