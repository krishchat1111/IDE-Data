"""inventory of each structure: what every chain is and what is modeled in it.
"""

from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from src.download import DATA_DIR, PDB_IDS

# Residues the project depends on (Mancl et al. 2026, Figs. 4 and 6).
KEY_RESIDUES = (309, 311, 381, 668)

# The nitrogens at the end of an arginine side chain, which carry its positive charge.
ARG_NITROGENS = ("NE", "NH1", "NH2")


def molecule_names(cif_path):
    """Maps each chain ID to the name of its molecule, {"A": "Insulin-degrading enzyme"}.
    """
    tables = MMCIF2Dict(cif_path)
    descriptions = dict(zip(tables["_entity.id"], tables["_entity.pdbx_description"]))

    names = {}
    for entity_id, chain_ids in zip(
        tables["_entity_poly.entity_id"], tables["_entity_poly.pdbx_strand_id"]
    ):
        for chain_id in chain_ids.split(","):
            names[chain_id] = descriptions[entity_id]
    return names


def modeled_residues(chain):
    """Map residue number to Residue for the protein residues in a chain.
    """
    return {residue.id[1]: residue for residue in chain if residue.id[0] == " "}


def find_gaps(residue_numbers):
    """Return the stretches of missing residues inside a chain.
    """
    gaps = []
    for current, following in zip(residue_numbers, residue_numbers[1:]):
        if following - current > 1:
            gaps.append((current + 1, following - 1))
    return gaps


def describe_chain(chain, molecule):
    """Print the inventory for one chain."""
    residues = modeled_residues(chain)
    numbers = list(residues)
    print(f"\n  Chain {chain.id}: {molecule}")
    print(f"    modeled:  {numbers[0]}-{numbers[-1]} ({len(numbers)} residues)")

    gaps = [f"{first}-{last}" for first, last in find_gaps(numbers)]
    print(f"    gaps:     {', '.join(gaps) or 'none'}")

    names = [
        f"{number} {residues[number].resname if number in residues else 'not modeled'}"
        for number in KEY_RESIDUES
    ]
    print(f"    key:      {', '.join(names)}")

    if 668 in residues:
        atoms = [
            f"{name} {'yes' if name in residues[668] else 'MISSING'}" for name in ARG_NITROGENS
        ]
        print(f"    668 tips: {', '.join(atoms)}")


def main():
    parser = MMCIFParser(QUIET=True)
    for pdb_id in PDB_IDS:
        cif_path = DATA_DIR / f"{pdb_id}.cif"
        structure = parser.get_structure(pdb_id, cif_path)
        names = molecule_names(cif_path)

        print(f"\n{pdb_id}")
      
        for chain in structure[0]:
            describe_chain(chain, names[chain.id])


if __name__ == "__main__":
    main()
