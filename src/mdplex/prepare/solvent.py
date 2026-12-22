"""Box shape and solvent composition. Pure arithmetic, no chemistry libraries."""

from __future__ import annotations

import math
from dataclasses import dataclass

Matrix = tuple[tuple[float, float, float], ...]

# Lattice vectors for a unit distance between periodic images, in the reduced
# form that both GROMACS and OpenMM require.
BOX_SHAPES: dict[str, Matrix] = {
    "cubic": ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
    "dodecahedron": ((1, 0, 0), (0, 1, 0), (0.5, 0.5, math.sqrt(2) / 2)),
    "octahedron": (
        (1, 0, 0),
        (1 / 3, 2 * math.sqrt(2) / 3, 0),
        (-1 / 3, math.sqrt(2) / 3, math.sqrt(6) / 3),
    ),
}

WATER_MASS = 18.015
WATER_MOLARITY = 55.4
# Below the density of water, so packing converges. NPT closes the difference.
PACKING_DENSITY_G_ML = 0.9
DALTON_PER_NM3_AT_1_G_ML = 602.214


@dataclass(frozen=True)
class Composition:
    waters: int
    cations: int
    anions: int


def box_vectors(shape: str, image_distance_nm: float) -> Matrix:
    a, b, c = (
        (row[0] * image_distance_nm, row[1] * image_distance_nm, row[2] * image_distance_nm)
        for row in BOX_SHAPES[shape]
    )
    return (a, b, c)


def box_volume(vectors: Matrix) -> float:
    """Volume of a box in reduced form, where the matrix is lower triangular."""
    return vectors[0][0] * vectors[1][1] * vectors[2][2]


def composition(
    volume_nm3: float,
    solute_mass: float,
    solute_charge: int,
    salt_mass: float,
    conc_M: float,
    neutralize: bool,
) -> Composition:
    """Count the water and monovalent ions that fill the box around the solute.

    With `neutralize`, the salt count follows SLTCAP (Schmit et al. 2018), which
    corrects the bulk concentration for the counter-ions of a charged solute.
    """
    solvent_mass = volume_nm3 * PACKING_DENSITY_G_ML * DALTON_PER_NM3_AT_1_G_ML - solute_mass
    if solvent_mass <= 0:
        raise ValueError("the box is too small to hold any solvent")

    bulk_pairs = solvent_mass * conc_M / (WATER_MOLARITY * WATER_MASS)
    pairs = bulk_pairs
    if neutralize and bulk_pairs > 0:
        ratio = abs(solute_charge) / (2 * bulk_pairs)
        pairs = bulk_pairs * (math.sqrt(1 + ratio * ratio) - ratio)
    salt = round(pairs)

    waters = round((solvent_mass - salt * salt_mass) / WATER_MASS)
    extra_cations = max(-solute_charge, 0) if neutralize else 0
    extra_anions = max(solute_charge, 0) if neutralize else 0
    return Composition(waters, salt + extra_cations, salt + extra_anions)
