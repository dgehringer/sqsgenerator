import collections

import numpy as np
import pytest

from sqsgenerator.core import (
    StructureDouble,
    StructureFloat,
    StructureFormat,
    WireFormat,
)

try:
    from pymatgen.core import Structure

    HAVE_PYMATGEN = True
except ImportError:
    HAVE_PYMATGEN = False


def make_structure(
    structure_type: type[StructureFloat] | type[StructureDouble],
) -> StructureFloat | StructureDouble:
    return structure_type(
        np.diag([1, 2, 3]),
        np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]]),
        [4] * 2 + [13] * 2,
    )


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_equals(structure_type):
    assert make_structure(structure_type) == make_structure(structure_type)


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_supercell(structure_type):
    structure = make_structure(structure_type)
    with pytest.raises(TypeError):
        structure * 4  # ty: ignore[unsupported-operator]
    with pytest.raises(TypeError):
        structure * "45"  # ty: ignore[unsupported-operator]

    assert structure * (1, 1, 1) == structure

    assert structure * (2, 2, 2) == structure.supercell(2, 2, 2)

    supercell = structure * (1, 2, 3)
    assert len(supercell) == len(structure) * 6

    assert np.allclose(supercell.lattice, structure.lattice * np.diag([1, 2, 3]))


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_orthorhombic(structure_type):
    # orthorhombic cell: three distinct edge lengths, all angles 90 degrees
    lattice = np.diag([3.1, 4.2, 5.3])
    coords = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
    structure = structure_type(lattice, coords, [26, 26])

    assert np.allclose(structure.lattice, lattice)

    # a supercell scales each lattice vector independently: L' = diag(n) @ L
    supercell = structure * (2, 1, 3)
    assert len(supercell) == len(structure) * 6
    assert np.allclose(supercell.lattice, np.diag([2, 1, 3]) @ lattice)

    # the orthorhombic cell survives a round-trip through every readable format
    for fmt in (StructureFormat.sqsgen, StructureFormat.poscar):
        assert structure == structure_type.from_format(structure.to_format(fmt), fmt)
    assert structure == structure_type.from_string(
        structure.dump(WireFormat.msgpack), WireFormat.msgpack
    )


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_supercell_triclinic(structure_type):
    # regression for #106: lattice rows are vectors (pymatgen/ASE convention), so a
    # supercell left-multiplies by diag(n) -> L' = diag(a, b, c) @ L. For a sheared
    # (non-orthogonal) cell this differs from the wrong L @ diag(n), which would scale
    # Cartesian columns and shear the cell instead of scaling each lattice vector.
    lattice = np.array(
        [
            [3.0, 0.0, 0.0],
            [1.5, 3.0, 0.0],  # b tilted into the a direction -> off-diagonal term
            [0.0, 0.0, 4.0],
        ]
    )
    coords = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])
    structure = structure_type(lattice, coords, [26, 26])

    # the lattice is stored exactly as given, row for row
    assert np.allclose(structure.lattice, lattice)

    n = (2, 3, 1)
    supercell = structure * n
    assert len(supercell) == len(structure) * 6

    # the sheared cell is what makes the test meaningful: the two orderings disagree
    assert not np.allclose(np.diag(n) @ lattice, lattice @ np.diag(n))
    assert np.allclose(supercell.lattice, np.diag(n) @ lattice)

    # equivalently, each lattice vector (row) is scaled by its own replication factor
    for axis, factor in enumerate(n):
        assert np.allclose(supercell.lattice[axis], factor * lattice[axis])


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_symbols(structure_type):
    # symbols are the element names of the atomic numbers in species, in order
    structure = make_structure(structure_type)
    assert structure.species == [4, 4, 13, 13]
    assert structure.symbols == ["Be", "Be", "Al", "Al"]


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_supercell_composition(structure_type):
    # a supercell replicates every atom a*b*c times, preserving the composition ratio
    structure = make_structure(structure_type)
    supercell = structure * (2, 2, 2)
    assert collections.Counter(supercell.species) == collections.Counter(
        {
            specie: count * 8
            for specie, count in collections.Counter(structure.species).items()
        }
    )


@pytest.mark.skipif(not HAVE_PYMATGEN, reason="pymatgen not installed")
@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_supercell_pymatgen(structure_type):
    structure = make_structure(structure_type)

    def to_pymatgen(s: StructureFloat | StructureDouble) -> Structure:
        return Structure(
            s.lattice,
            s.symbols,
            s.frac_coords,
            coords_are_cartesian=False,
        )

    pymatgen_structure = to_pymatgen(structure)

    supercell = (1, 2, 3)
    assert pymatgen_structure * supercell == to_pymatgen(structure * supercell)


@pytest.mark.skipif(not HAVE_PYMATGEN, reason="pymatgen not installed")
@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_vacancies(structure_type):
    structure = structure_type(
        np.diag([1, 2, 3]),
        np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]]),
        [4] * 2 + [0] * 2,
    )

    assert len(structure) == 4
    assert len(structure.without_vacancies()) == 2
    # without_vacancies is an idempotent operation
    assert len(structure.without_vacancies()) == len(
        structure.without_vacancies().without_vacancies()
    )
    assert structure.without_vacancies().species == [4, 4]
