"""Known answers for find_gaps."""

import pytest

from src.inspect_structure import find_gaps


@pytest.mark.parametrize(
    "residue_numbers, expected",
    [
        ([47, 48, 49], []),
        ([47, 48, 51], [(49, 50)]),
        ([55, 56, 58, 59], [(57, 57)]),
        ([1, 2, 5, 6, 10], [(3, 4), (7, 9)]),
        ([47], []),
    ],
    ids=["no gap", "one gap", "one missing residue", "two gaps", "single residue"],
)
def test_find_gaps(residue_numbers, expected):
    assert find_gaps(residue_numbers) == expected
