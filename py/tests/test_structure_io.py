import os.path
import tempfile

import numpy as np
import pytest

from sqsgenerator._adapters import available_formats, read, to_pymatgen, write
from sqsgenerator.core import (
    StructureDouble,
    StructureFloat,
    StructureFormat,
    WireFormat,
)

try:
    from pymatgen.core import Structure
    from pymatgen.io.vasp import Poscar
except ImportError:
    HAVE_PYMATGEN = False
else:
    HAVE_PYMATGEN = True

try:
    from ase import Atoms
except ImportError:
    HAVE_ASE = False
else:
    HAVE_ASE = True


def make_structure(
    structure_type: type[StructureFloat] | type[StructureDouble],
) -> StructureFloat | StructureDouble:
    return structure_type(
        np.diag([1, 2, 3]),
        np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]]),
        [4] * 4,
    )


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
@pytest.mark.parametrize("fmt", [StructureFormat.pymatgen, StructureFormat.sqsgen])
def test_structure_json(structure_type, fmt):
    structure = make_structure(structure_type)
    assert structure == structure_type.from_format(structure.to_format(fmt), fmt)


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_poscar(structure_type):
    structure = make_structure(structure_type)
    assert structure == structure_type.from_format(
        structure.to_format(StructureFormat.poscar), StructureFormat.poscar
    )


@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_binary(structure_type):
    structure = make_structure(structure_type)
    assert structure == structure_type.from_string(
        structure.dump(WireFormat.msgpack), WireFormat.msgpack
    )


@pytest.mark.skipif(not HAVE_PYMATGEN, reason="pymatgen not installed")
@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_structure_pymatgen(structure_type):
    structure = make_structure(structure_type) * (2, 2, 2)

    def to_pymatgen_structure(s: StructureFloat | StructureDouble) -> Structure:
        return Structure(
            s.lattice,
            s.symbols,
            s.frac_coords,
            coords_are_cartesian=False,
        )

    pymatgen_structure = to_pymatgen_structure(structure)

    assert (
        Poscar.from_str(structure.to_format(StructureFormat.poscar)).structure
        == pymatgen_structure
    )
    assert (
        Structure.from_str(structure.to_format(StructureFormat.pymatgen), fmt="json")
        == pymatgen_structure
    )

    cif_structure = Structure.from_str(
        structure.to_format(StructureFormat.cif), fmt="cif"
    )
    if structure_type is StructureDouble:
        assert cif_structure == pymatgen_structure
    else:
        from pymatgen.analysis.structure_matcher import (
            ElementComparator,
            StructureMatcher,
        )

        matcher = StructureMatcher(
            ltol=1e-3,
            stol=1e-3,
            angle_tol=0.1,
            primitive_cell=False,
            scale=False,
            attempt_supercell=False,
            comparator=ElementComparator(),
        )
        assert matcher.fit(cif_structure, pymatgen_structure)


@pytest.mark.parametrize("fmt", available_formats())
@pytest.mark.parametrize("structure_type", [StructureFloat, StructureDouble])
def test_write_read(structure_type, fmt):
    structure = make_structure(structure_type) * (2, 2, 2)
    pymatgen_structure = to_pymatgen(structure)

    if fmt == "sqsgen.cif" or fmt == "cif":
        pytest.skip(f"Skipping {fmt} sqsgen CIF")

    with tempfile.TemporaryDirectory() as temp_dir:
        name = os.path.join(temp_dir, f"test.{fmt}")
        write(structure, name)
        loaded = to_pymatgen(read(name))
        assert pymatgen_structure == loaded
