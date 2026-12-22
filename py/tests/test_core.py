import collections

import numpy as np
import pytest

from sqsgenerator import optimize, parse_config
from sqsgenerator.core import (
    PairSroParameter,
    StructureDouble,
    StructureFloat,
    TripletSroParameter,
)


def make_config(prec: str = "double", **overrides) -> dict:
    """A small bcc W-Al configuration: 3x3x3 of a 2-site cell, composition W45/Al9."""
    config = {
        "prec": prec,
        "pairs": True,
        "triplets": True,
        "chunk_size": 1000,
        "structure": {
            "species": ["Al", "Al"],
            "supercell": [3, 3, 3],
            "lattice": [[2.86, 0, 0], [0, 2.86, 0], [0, 0, 2.86]],
            "coords": [[0, 0, 0], [0.5, 0.5, 0.5]],
        },
        "composition": [{"W": 45, "Al": 9}],
    }
    config.update(overrides)
    return config


@pytest.mark.parametrize("prec", ["single", "double"])
def test_optimize_composition(prec):
    results = optimize(make_config(prec))
    assert len(results) > 0

    structure = results.best().structure()
    # interact mode yields a single structure (not a per-sublattice list)
    assert isinstance(structure, (StructureFloat, StructureDouble))
    # the requested composition is realized (W -> Z=74, Al -> Z=13) on 54 sites
    assert collections.Counter(structure.species) == collections.Counter(
        {74: 45, 13: 9}
    )

    best = results.best()

    # best() is the global minimum of the primary objective
    primaries = [results[i].objective[0] for i in range(len(results))]
    assert best.objective[0] == min(primaries)


@pytest.mark.parametrize("prec", ["single", "double"])
def test_optimize_preserves_lattice(prec):
    structure = optimize(make_config(prec)).best().structure()
    assert isinstance(structure, (StructureFloat, StructureDouble))
    # 3x3x3 supercell of a 2.86 A cubic cell
    assert len(structure) == 54
    assert np.allclose(structure.lattice, np.diag([8.58, 8.58, 8.58]))


@pytest.mark.parametrize("prec", ["single", "double"])
def test_seed_reproducible(prec):
    # a single worker thread with a fixed seed makes a random search reproducible
    config = make_config(
        prec,
        iteration={"mode": "random", "iterations": 2000},
        seed=[42],
        thread_config=1,
    )
    assert parse_config(config).seed == [42]

    def fingerprint(results):
        return collections.Counter(
            (round(results[i].objective[0], 10), tuple(results[i].species))
            for i in range(len(results))
        )

    assert fingerprint(optimize(parse_config(config))) == fingerprint(
        optimize(parse_config(config))
    )


@pytest.mark.parametrize("prec", ["single", "double"])
def test_sro_parameters(prec):
    best = optimize(make_config(prec)).best()

    # interact mode yields a flat list of pair/triplet parameters
    pairs = [p for p in (best.sro() or []) if isinstance(p, PairSroParameter)]
    assert pairs
    # species are rendered as element symbols and every parameter is finite
    assert {p.i for p in pairs} | {p.j for p in pairs} <= {"W", "Al"}
    assert all(np.isfinite(p.value) for p in pairs)

    triplets = [
        t for t in (best.sro_triplets() or []) if isinstance(t, TripletSroParameter)
    ]
    assert triplets
