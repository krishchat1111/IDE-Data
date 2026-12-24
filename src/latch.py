"""Table 3: does R668 touch D309 or E381 in the static models?

Mancl et al. 2026 see these contacts in simulations (Fig. 4C) but report that they are
absent from the cryo-EM and crystal structures. This checks that claim in every IDE chain.
"""

import numpy as np
import pandas as pd
from Bio.PDB import NeighborSearch

from src.domain_coordinates import RESULTS_DIR, STATES, load_ide_chains
from src.download import PROJECT_ROOT
from src.geometry import min_distance
from src.structure import ARG_NITROGENS

# The oxygens that carry the negative charge, and the one-letter code for each residue.
ACID_OXYGENS = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
ONE_LETTER = {"ASP": "D", "GLU": "E"}

# The salt-bridge cutoff
CONTACT_CUTOFF = 4.0
NEAR_MISS_CUTOFF = 6.0


PARTNERS = {
    309: (ARG_NITROGENS, ACID_OXYGENS["ASP"]),
    381: (ARG_NITROGENS, ACID_OXYGENS["GLU"]),
    311: (("CZ",), ("CZ",)),
}


def latch_distances(residues):
    """Map each partner residue number to its min_distance result from R668."""
    return {
        partner: min_distance(residues[668], r668_atoms, residues[partner], partner_atoms)
        for partner, (r668_atoms, partner_atoms) in PARTNERS.items()
    }


def nearby_acids(r668, cutoff):
    """List the Asp and Glu residues with a charged oxygen within cutoff of R668's nitrogens.
    """
    nitrogens = [r668[name] for name in ARG_NITROGENS if name in r668]
    if not nitrogens:
        return "not modeled"

    chain = r668.get_parent()
    oxygens = [
        atom
        for residue in chain.get_parent().get_residues()
        for atom in residue
        if atom.id in ACID_OXYGENS.get(residue.resname, ())
    ]
    search = NeighborSearch(oxygens)

    closest = {}
    for nitrogen in nitrogens:
        for oxygen in search.search(nitrogen.coord, cutoff):
            residue = oxygen.get_parent()
            distance = nitrogen - oxygen
            closest[residue] = min(distance, closest.get(residue, distance))

    labels = []
    for residue, distance in sorted(closest.items(), key=lambda item: item[1]):
        label = f"{ONE_LETTER[residue.resname]}{residue.id[1]}"
        if residue.get_parent() is not chain:
            label += f" in chain {residue.get_parent().id}"
        labels.append(f"{label} ({distance:.1f})")
    return "; ".join(labels) or "none"


def describe_latch(residues):
    """Return one chain's Table 3 measurements."""
    r668 = residues[668]
    row = {}
    for partner, result in latch_distances(residues).items():
        if result is None:
            row[f"r668_{partner}_A"] = row[f"r668_{partner}_atoms"] = "not modeled"
        else:
            distance, atoms = result
            row[f"r668_{partner}_A"] = round(float(distance), 2)
            row[f"r668_{partner}_atoms"] = "-".join(atoms)


    for partner in (309, 381):
        row[f"ca_ca_{partner}_A"] = float(r668["CA"] - residues[partner]["CA"])

    row["acids_within_4A"] = nearby_acids(r668, CONTACT_CUTOFF)
    row["acids_within_6A"] = nearby_acids(r668, NEAR_MISS_CUTOFF)
    row["r668_b_factor"] = np.mean([atom.bfactor for atom in r668])
    row["chain_median_b_factor"] = np.median(
        [atom.bfactor for residue in residues.values() for atom in residue]
    )
    return row


def main():
    rows = []
    for key, residues in load_ide_chains().items():
        pdb_id, chain_id = key
        rows.append(
            {
                "structure": pdb_id,
                "chain": chain_id,
                "state": STATES[key],
                **describe_latch(residues),
            }
        )
    table = pd.DataFrame(rows).round(2)

    RESULTS_DIR.mkdir(exist_ok=True)
    path = RESULTS_DIR / "table3_latch.csv"
    table.to_csv(path, index=False)
    print(table.T.to_string(header=False))
    print(f"\nSaved to {path.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
