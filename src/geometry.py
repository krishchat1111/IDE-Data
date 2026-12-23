import numpy as np


def dihedral_deg(p0, p1, p2, p3):
    """Return the signed dihedral angle of four points, in degrees from -180 to 180.
    """
    axis = (p2 - p1) / np.linalg.norm(p2 - p1)
    first = p0 - p1
    first = first - (first @ axis) * axis
    last = p3 - p2
    last = last - (last @ axis) * axis
    cosine_part = first @ last
    sine_part = np.cross(axis, first) @ last
    return np.degrees(np.arctan2(sine_part, cosine_part))


def rotation_angle_deg(rotation):
    """Return how far a 3x3 rotation matrix turns things, in degrees from 0 to 180.

    Uses angle = arccos((trace - 1) / 2)
    """
    cosine = (np.trace(rotation) - 1) / 2
    return np.degrees(np.arccos(np.clip(cosine, -1, 1)))


def min_distance(residue_a, atom_names_a, residue_b, atom_names_b):
    """Return the shortest distance between two groups of atoms, and which pair it is.

    """
    best = None
    for name_a in atom_names_a:
        for name_b in atom_names_b:
            if name_a not in residue_a or name_b not in residue_b:
                continue
            distance = residue_a[name_a] - residue_b[name_b]
            if best is None or distance < best[0]:
                best = (distance, (name_a, name_b))
    return best
