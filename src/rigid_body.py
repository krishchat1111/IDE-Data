"""How far IDE-N moves as a rigid body when IDE-C is held still.
"""

import numpy as np
import pandas as pd
from Bio.SVDSuperimposer import SVDSuperimposer

from src.domain_coordinates import (
    RESULTS_DIR,
    STATES,
    load_ide_chains,
    shared_residue_numbers,
)
from src.domains import DOMAINS, IDE_C, IDE_N
from src.download import PROJECT_ROOT
from src.geometry import rotation_angle_deg

REFERENCE = ("6B3Q", "A")


def numbers_in(domains, shared):
    """Return the shared residue numbers that fall in the given domains, in order."""
    ranges = [DOMAINS[domain] for domain in domains]
    return [n for n in sorted(shared) if any(first <= n <= last for first, last in ranges)]


def ca_coords(residues, numbers):
    """Return the C-alpha positions of the given residues, one row per residue."""
    return np.array([residues[number]["CA"].coord for number in numbers], dtype=float)


def rmsd(coords_a, coords_b):
    """Return the root-mean-square distance between matched rows, without any fitting."""
    squared_distances = np.sum((coords_a - coords_b) ** 2, axis=1)
    return np.sqrt(np.mean(squared_distances))


def fit(moving, reference):
    superimposer = SVDSuperimposer()
    superimposer.set(reference, moving)
    superimposer.run()
    rotation, translation = superimposer.get_rotran()
    return rotation, translation, superimposer.get_rms()


def align_on_ide_c(reference, moving, shared, numbers):
    """Fit moving onto reference using IDE-C only, then return its moved C-alphas.
    """
    ide_c = numbers_in(IDE_C, shared)
    rotation, translation, _ = fit(ca_coords(moving, ide_c), ca_coords(reference, ide_c))
    return ca_coords(moving, numbers) @ rotation + translation


def displacements(reference, moving, shared):
    """Map each shared residue number to how far its C-alpha moved after the IDE-C fit."""
    numbers = sorted(shared)
    moved = align_on_ide_c(reference, moving, shared, numbers)
    distances = np.linalg.norm(moved - ca_coords(reference, numbers), axis=1)
    return dict(zip(numbers, distances))


def compare(reference, moving, shared):
    """Return one comparison's Table 2 measurements."""
    everything = sorted(shared)
    _, _, global_rmsd = fit(ca_coords(moving, everything), ca_coords(reference, everything))

    ide_n = numbers_in(IDE_N, shared)
    reference_n = ca_coords(reference, ide_n)
    moved_n = align_on_ide_c(reference, moving, shared, ide_n)
    rotation, _, own_fit_rmsd = fit(moved_n, reference_n)

    return {
        "global_rmsd_A": global_rmsd,
        "ide_n_rmsd_after_ide_c_fit_A": rmsd(moved_n, reference_n),
        "ide_n_rotation_deg": rotation_angle_deg(rotation),
        "ide_n_rmsd_after_own_fit_A": own_fit_rmsd,
    }


def main():
    chains = load_ide_chains()
    shared = shared_residue_numbers(chains)

    rows = []
    for key, residues in chains.items():
        if key == REFERENCE:
            continue
        pdb_id, chain_id = key
        rows.append(
            {
                "reference": " ".join(REFERENCE),
                "structure": pdb_id,
                "chain": chain_id,
                "state": STATES[key],
                **compare(chains[REFERENCE], residues, shared),
            }
        )
    table = pd.DataFrame(rows).round(2)

    RESULTS_DIR.mkdir(exist_ok=True)
    path = RESULTS_DIR / "table2_rigid_body.csv"
    table.to_csv(path, index=False)
    print(f"{table.to_string(index=False)}\n\nSaved to {path.relative_to(PROJECT_ROOT)}")


if __name__ == "__main__":
    main()
