r"""G06i: the radial builders reproduce the stored harness bytes (N06, spec 7.7 row G06i; D9).

``radial_interior_space`` and ``radial_boundary_space``, built from ``SNProblem._radial_characteristic_builder_args()``, reproduce the stored harness rows ``radial_characteristic_interior_space`` (group (d))
and ``radial_characteristic_boundary_space`` (groups (b) and (d)) on the sphere and cylinder at ``ng`` 1, 2, 3, and the record's ``metric_diagonal`` and ``apply_metric(ones)`` of the interior (group (b)). The
summand labels are ``leg_label(level, sign)`` in the walk's order; each summand is ``<energy, cells>`` or ``<energy, corner ()>``. First red on the base: import only (the two builders and ``leg_label`` are not
in ``radial_characteristic_space.py``). Mutation: replace ``V(R)`` by the face area ``A_f`` and the bytes differ. Host-keyed (stored LAPACK-path bytes); not in the CI step.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _fixtures as fx, _snapshot as snap, _trace_gate_fixtures as g

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/cross_method/w1/test_snapshot_harness.py")]


def _built(problem):
    from orpheus.numerics.spaces.radial_characteristic_space import radial_boundary_space, radial_interior_space

    levels, energy, nx, cell_volumes = problem._radial_characteristic_builder_args()
    return radial_interior_space(levels, energy, nx, cell_volumes), radial_boundary_space(levels, energy, nx, cell_volumes)


@pytest.mark.parametrize("kind", ["sphere", "cylinder"])
@pytest.mark.parametrize("ng", fx.GROUPS)
def test_the_builders_reproduce_the_stored_bytes_and_label_each_leg(kind: str, ng: int) -> None:
    from orpheus.numerics.spaces.radial_characteristic_space import leg_label

    problem, _ = fx.sn_problem(kind, ng)
    interior, boundary = _built(problem)
    energy = g.energy_factor(problem)
    name = snap.sn_fixture_name(kind, ng)
    live = {
        "interior": (interior, "radial_interior"),
        "boundary": (boundary, "radial_boundary"),
    }
    recorded = np.load(Path(__file__).resolve().parent / "trace_probes" / "trace_probes.npz")
    for tag, (space, prefix) in live.items():
        n = int(space.n_coordinates)
        got = {
            "metric_diagonal": np.ascontiguousarray(space.metric_diagonal()).reshape(-1),
            "apply_metric_ones": snap._apply(space, "apply_metric", np.ones(n)),
            "apply_metric": snap._apply(space, "apply_metric", snap._probe_vector(n)),
            "apply_inverse_metric": snap._apply(space, "apply_inverse_metric", snap._probe_vector(n)),
        }
        for quantity, array in got.items():
            stored = recorded[f"{name}::{prefix}.{quantity}"]
            if array.tobytes() != stored.tobytes():
                pytest.fail(f"{name} {tag} {quantity}: differs from the stored bytes")
    levels = tuple(problem.radial_characteristic_levels)
    expected = tuple(leg_label(level, sign) for level in levels for sign in (-1, +1))
    literal = tuple(f"level{level}{mark}" for level in levels for mark in ("-", "+"))
    if expected != literal:
        pytest.fail(f"{name}: leg_label is not the literal 'level<k>-'/'level<k>+' spelling: {expected} against {literal}")
    if tuple(interior.summand_labels) != literal or tuple(boundary.summand_labels) != literal:
        pytest.fail(f"{name}: the summand labels {tuple(interior.summand_labels)}, {tuple(boundary.summand_labels)} are not the literal labels {literal} in the walk's order")
    for label in interior.summand_labels:
        if interior.summand(label).factor("energy") != energy or boundary.summand(label).factor("energy") != energy:
            pytest.fail(f"{name}: a summand's energy factor is not the problem's bulk energy factor")
    for label in interior.summand_labels:
        if tuple(interior.summand(label).labels) != ("energy", "cells"):
            pytest.fail(f"{name}: an interior summand is not <energy, cells>")
    for label in boundary.summand_labels:
        if tuple(boundary.summand(label).labels) != ("energy", "corner") or boundary.summand(label).shape != (ng,):
            pytest.fail(f"{name}: a boundary summand is not <energy, corner ()> of shape ({ng},)")
