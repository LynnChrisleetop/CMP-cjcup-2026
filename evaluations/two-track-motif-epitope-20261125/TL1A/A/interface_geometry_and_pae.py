from hashlib import sha256
import json
from pathlib import Path
import re
import numpy as np
from Bio.PDB import PDBParser
from scipy.spatial.distance import cdist
import pyrosetta
from pyrosetta.rosetta.protocols.rosetta_scripts import XmlObjects

HERE = Path(__file__).resolve().parent
PDB = PDBParser(QUIET=True)
CONFIG = '''<ROSETTASCRIPTS>
<MOVERS><InterfaceAnalyzerMover name="geometry" interface="ABC_D"
  pack_input="false" pack_separated="false"/></MOVERS>
<PROTOCOLS><Add mover_name="geometry"/></PROTOCOLS>
<OUTPUT/>
</ROSETTASCRIPTS>'''

def saved_pae(path):
    model = PDB.get_structure("archive", path)[0]
    chains = {chain: list(model[chain]) for chain in "ABCD"}
    assert list(c.id for c in model) == list("ABCD"), path
    source = path.with_name("confidence-native.npz")
    with np.load(source) as native:
        pae = native["pae_angstrom"].copy()
    assert [len(c) for c in chains.values()] == [180, 180, 180, 80]
    assert pae.shape == (620, 620) and np.isfinite(pae).all(), source
    binder = np.array([r["CA"].coord for r in chains["D"]])
    out = {}
    for n, label in enumerate("ABC"):
        span = slice(180 * n, 180 * (n + 1))
        target = np.array([r["CA"].coord for r in chains[label]])
        contact = cdist(target, binder) < 8.0
        for key, value in ((label + "_to_D", pae[span, 540:]),
                           ("D_to_" + label, pae[540:, span].T)):
            s = value[contact]
            out[key] = {
                "contact_pairs": s.size,
                "PAE_lt_10A_on_contacts": int(np.count_nonzero(s < 10)),
                "median_PAE_A": float(np.median(s)) if s.size else None,
                "p90_PAE_A": float(np.quantile(s, .9)) if s.size else None,
            }
    return {
        "archive_natives_path": str(source),
        "archive_natives_sha256": sha256(source.read_bytes()).hexdigest(),
        "seed": int(re.search(r"/seed(\d+)/", str(path))[1]),
        "direction_contact_medians": out,
        "C117_to_D55_PAE_A": float(pae[360 + 116, 540 + 54]),
        "D55_to_C117_PAE_A": float(pae[540 + 54, 360 + 116]),
    }

def interface_xml(path):
    pose = pyrosetta.pose_from_pdb(str(path))
    mover = XmlObjects.create_from_string(CONFIG).get_mover("geometry")
    mover.set_compute_interface_sc(True)
    mover.set_compute_interface_delta_hbond_unsat(True)
    mover.set_compute_packstat(False)
    mover.apply(pose)
    data = mover.get_all_data()
    polar = [
        {"chain": chain, "residue": int(position), "atom": atom}
        for chain, position, atom in re.findall(
            r"//([ABCD])/(\d+)/([A-Za-z0-9]+)", mover.get_pymol_sel_hbond_unsat()
        )
    ]
    assert len(polar) == mover.get_interface_delta_hbond_unsat(), path
    counts = {chain: sum(x["chain"] == chain for x in polar) for chain in "ABCD"}
    charge_sites = [x for x in polar if x["chain"] == "D" and x["residue"] in (53, 55)]
    return {
        "Lawrence_Colman_Sc": data.sc_value,
        "new_buried_unsatisfied_atom_count_Rosetta": mover.get_interface_delta_hbond_unsat(),
        "unsatisfied_atoms_by_chain": counts,
        "unsatisfied_atoms": polar,
        "D53_and_D55_unsatisfied_atoms": charge_sites,
    }

def main():
    pyrosetta.init("-mute all -ignore_zero_occupancy false -constant_seed -jran 1259 -no_fconfig")
    diagnosis = json.loads((HERE / "diagnosis.json").read_text())
    report = {
        "geometric_scope": "Full trimer ABC against binder D. No additional packing. Rosetta reports newly buried unsatisfied atoms and may count donor hydrogens separately.",
        "confidence_scope": "Native PAE comes from the archived model before any local geometry operations. No PAE is computed for repacked or minimized coordinates.",
        "paired_comparison": "Fixed_2, A53E and A53Q are archived seed62. Followup_1 seed59 is descriptive.",
        "results": {},
    }
    for name, path in diagnosis["sources"].items():
        r = {"raw_direction_pae": saved_pae(Path(path))}
        for mode in ("raw", "repack", "backbone"):
            r[mode] = interface_xml(HERE / f"{name}-{mode}.pdb")
        report["results"][name] = r
        print(name, [(m, r[m]["Lawrence_Colman_Sc"], r[m]["new_buried_unsatisfied_atom_count_Rosetta"])
                     for m in ("raw", "repack", "backbone")], flush=True)
    dest = HERE / "interface-geometry-and-pae.json"
    tmp = dest.with_suffix(".tmp")
    tmp.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    tmp.replace(dest)

if __name__ == "__main__":
    main()

