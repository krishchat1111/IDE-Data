"""Table 1: the D1-D4 distance and D1-D2-D3-D4 dihedral of every IDE chain.

These are the two numbers Mancl et al. 2026 use to track IDE's motion (Figs. 2 and 4).
"""

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser

from src.domains import DOMAINS
from src.download import DATA_DIR, PDB_IDS, PROJECT_ROOT
from src.geometry import dihedral_deg
from src.inspect_structure import modeled_residues, molecule_names

RESULTS_DIR = PROJECT_ROOT / "results"
IDE_NAME = "Insulin-degrading enzyme"


STATES = {
    ("6B3Q", "A"): "pC",
    ("6B3Q", "B"): "pC",
    ("6BF8", "A"): "pO",
    ("6BF8", "B"): "O",
}


def load_ide_chains():
    """Map (PDB ID, chain ID) to that chain's residues"""
    parser = MMCIFParser(QUIET=True)
    chains = {}
    for pdb_id in PDB_IDS:
        cif_path = DATA_DIR / f"{pdb_id}.cif"
        names = molecule_names(cif_path)
        for chain in parser.get_structure(pdb_id, cif_path)[0]:
            if names[chain.id] == IDE_NAME:
                chains[pdb_id, chain.id] = modeled_residues(chain)
    return chains


def shared_residue_numbers(chains):
    """Return the residue numbers that are modeled in every chain.
    """
    return set.intersection(*(set(residues) for residues in chains.values()))


def domain_center(residues, domain, shared):
    """Return the average C-alpha position of a domain, using only shared residues."""
    first, last = DOMAINS[domain]
    coords = [
        residues[number]["CA"].coord for number in range(first, last + 1) if number in shared
    ]
    return np.mean(coords, axis=0, dtype=float)


def main():
    chains = load_ide_chains()
    shared = shared_residue_numbers(chains)

    print("Residues averaged in each domain:")
    for domain, (first, last) in DOMAINS.items():
        used = sum(first <= number <= last for number in shared)
        print(f"  {domain}: {used} of {last - first + 1}")

    rows = []
    for (pdb_id, chain_id), residues in chains.items():
        d1, d2, d3, d4 = (domain_center(residues, domain, shared) for domain in DOMAINS)
        rows.append(
            {
                "structure": pdb_id,
                "chain": chain_id,
                "state": STATES[pdb_id, chain_id],
                "d1_d4_distance_A": np.linalg.norm(d4 - d1),
                "d1_d2_d3_d4_dihedral_deg": dihedral_deg(d1, d2, d3, d4),
            }
        )
    table = pd.DataFrame(rows).round(2)

    RESULTS_DIR.mkdir(exist_ok=True)
    path = RESULTS_DIR / "table1_coordinates.csv"
    table.to_csv(path, index=False)
    print(f"\n{table.to_string(index=False)}\n\nSaved to {path.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
