"""Known answers for the geometry functions."""

import math

import numpy as np
import pytest
from Bio.PDB.Atom import Atom
from Bio.PDB.Residue import Residue
from Bio.PDB.vectors import Vector, calc_dihedral, m2rotaxis, rotaxis2m

from src.geometry import dihedral_deg, min_distance, rotation_angle_deg


@pytest.mark.parametrize(
    "p3, expected",
    [((0, 1, 1), -90), ((0, 1, -1), 90), ((1, 1, 0), 0)],
    ids=["minus 90", "plus 90", "zero"],
)
def test_dihedral_known_answers(p3, expected):
    points = np.array([(1, 0, 0), (0, 0, 0), (0, 1, 0), p3], dtype=float)
    assert dihedral_deg(*points) == pytest.approx(expected)


def test_dihedral_matches_biopython():
    # Random points catch mistakes the tidy cases hide, such as assuming that the
    # vectors have length 1 or meet at right angles. The fixed seed keeps it repeatable.
    rng = np.random.default_rng(seed=0)
    for points in rng.uniform(-50, 50, size=(100, 4, 3)):
        expected = math.degrees(calc_dihedral(*[Vector(point) for point in points]))
        assert dihedral_deg(*points) == pytest.approx(expected, abs=1e-4)


@pytest.mark.parametrize(
    "rotation, expected",
    [
        ([[0, -1, 0], [1, 0, 0], [0, 0, 1]], 90),
        ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], 0),
    ],
    ids=["90 about z", "identity"],
)
def test_rotation_known_answers(rotation, expected):
    assert rotation_angle_deg(np.array(rotation, dtype=float)) == pytest.approx(expected)


def test_rotation_matches_biopython():
    rng = np.random.default_rng(seed=0)
    for _ in range(100):
        rotation = rotaxis2m(rng.uniform(0.1, 3.0), Vector(rng.normal(size=3)))
        expected = math.degrees(m2rotaxis(rotation)[0])
        assert rotation_angle_deg(rotation) == pytest.approx(expected, abs=1e-4)


def test_rotation_survives_rounding():
    # Rounding can push the arccos input just past 1, where arccos has no answer.
    assert rotation_angle_deg(np.eye(3) * (1 + 1e-15)) == pytest.approx(0)


def make_residue(name, atoms):
    """Build a small residue from {atom name: position}."""
    residue = Residue((" ", 1, " "), name, "")
    for atom_name, position in atoms.items():
        coord = np.array(position, dtype=float)
        residue.add(Atom(atom_name, coord, 0, 1, " ", atom_name, 1, element=atom_name[0]))
    return residue



ARGININE = make_residue("ARG", {"CA": (3, 3, 0), "NE": (-9, 0, 0), "NH1": (0, 0, 0)})
ASPARTATE = make_residue("ASP", {"OD1": (0, 12, 0), "OD2": (3, 4, 0)})


def test_min_distance_finds_the_closest_listed_pair():
    distance, atoms = min_distance(ARGININE, ("NE", "NH1"), ASPARTATE, ("OD1", "OD2"))
    assert distance == pytest.approx(5)
    assert atoms == ("NH1", "OD2")


def test_min_distance_skips_missing_atoms():
    # NH2 isn't modeled, so NE to OD2 is the only pair: sides 12 and 4.
    distance, atoms = min_distance(ARGININE, ("NE", "NH2"), ASPARTATE, ("OD2",))
    assert distance == pytest.approx(math.hypot(12, 4))
    assert atoms == ("NE", "OD2")


def test_min_distance_is_none_when_nothing_is_modeled():
    assert min_distance(ARGININE, ("NH2",), ASPARTATE, ("OD1", "OD2")) is None
