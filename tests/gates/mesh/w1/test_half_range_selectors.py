r"""G02a's nudged-fixture row: every selector reads the half-range owner (N02, spec 7.3).

The fixture is the shipped ``product(2, 4)`` with its 4 exactly-zero ``mu_x`` replaced by ``9.5e-16`` (a ``dataclasses.replace`` of the
measure). For ``xmin`` and ``xmax`` the readers of "which ordinates leave the face" must give one index set: ``face_outflow_ordinates``,
the x label of ``Quadrature.octants`` and ``half_range(quad, 0, sign=+-1)``; the reader of the holder (``SNMethodSpace._half_ranges``, which the trace tiers
read) is gated in ``tests/gates/cross_method/w1/test_trace_selectors.py``, since the layer of this file cannot import ``orpheus.sn``. The file lives under ``tests/gates/mesh/w1`` because it calls ``face_outflow_ordinates``, and the
test-layer gate refuses an import of ``orpheus.mesh`` from ``tests/gates/numerics``.

Exact on any host: integer index sets of a fixed fixture, no LAPACK or libm result compared.

The two rebinding mutants (each consumer's ``half_range`` name replaced by a ``1e-15`` tolerance classifier) must each redden the
agreement row; each is installed on a module that binds the name, and the same ``4 eps`` copy does not redden it at ``9.5e-16``.
"""

from __future__ import annotations


import numpy as np
import pytest

from orpheus.mesh import axis as mesh_axis
from orpheus.mesh.axis import face_outflow_ordinates
from orpheus.numerics.quadrature import directional
from tests.gates import _half_range_helpers as H
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.domain import orbit_space_of
from orpheus.geometry.face import Face

pytestmark = pytest.mark.foundation

_FACES = ((Face(0, -1), -1), (Face(0, +1), +1))
#: The slab's section, whose column 0 is the normal of both faces.
_SLAB = orbit_space_of(CoordSystem.CARTESIAN, 1).section


def _owner():
    from orpheus.numerics.tangential import half_range

    return half_range


def disagreements(quad) -> list[str]:
    r"""What the readers of the half-range say differently on ``quad``, face by face; an empty list is one answer. Owner not consulted."""
    x_label = H.octant_labels(quad)
    x_label = x_label if x_label.ndim == 1 else x_label[:, 0]
    bad: list[str] = []
    for face, sign in _FACES:
        out = {
            "face_outflow_ordinates": tuple(face_outflow_ordinates(_SLAB, face, quad).tolist()),
            "octant label": tuple(np.flatnonzero(x_label == sign).tolist()),
        }
        inn = {
            "octant label": tuple(np.flatnonzero(x_label == -sign).tolist()),
        }
        if len(set(out.values())) != 1:
            bad.append(f"{face} outflow: {out}")
        if len(set(inn.values())) != 1:
            bad.append(f"{face} inflow: {inn}")
    return bad


def test_every_selector_reads_the_owner_on_a_nudged_fixture() -> None:
    quad = H.nudged_product(9.5e-16)
    mu_x = np.asarray(quad.mean_axis_cosine(0))
    assert int(np.sum((mu_x > 0) & (mu_x < 1e-10))) == 4, "the fixture is not nudged (activation)"

    bad = disagreements(quad)
    assert not bad, f"the readers disagree among themselves: {bad}"

    half_range = _owner()
    for face, sign in _FACES:
        half = half_range(quad, 0, sign=sign)
        assert tuple(face_outflow_ordinates(_SLAB, face, quad).tolist()) == tuple(half.outflow.indices)
    xmax = half_range(quad, 0, sign=+1)
    assert (len(xmax.outflow.indices), len(xmax.inflow.indices)) == (6, 2), (xmax.outflow.indices, xmax.inflow.indices)


def test_the_agreement_instrument_reads_no_disagreement_on_the_exact_zero_fixture() -> None:
    r"""Control that runs on any tree: on the exact-zero shipped fixture the readers agree (no disagreement is read for nothing)."""
    from orpheus.numerics.quadrature import Quadrature

    assert disagreements(Quadrature.product(n_mu=2, n_phi=4)) == []


@pytest.mark.parametrize("mod", [mesh_axis, directional], ids=["mesh.axis", "directional"])
def test_a_banded_owner_in_one_consumer_reddens_the_agreement_row(mod, monkeypatch: pytest.MonkeyPatch) -> None:
    r"""Mutation: the ``half_range`` name that the module binds replaced by the ``1e-15`` tolerance classifier; the row must read a disagreement.

    Precondition: the honest fixture reads none. The precondition and the patch both need the module to bind ``half_range``
    (``raising=True``), so each arm is red until its consumer calls the owner.
    """
    quad = H.nudged_product(9.5e-16)
    assert disagreements(quad) == [], "the readers disagree before the mutation"
    monkeypatch.setattr(mod, "half_range", H.banded_owner(1e-15))
    after = disagreements(H.nudged_product(9.5e-16))
    assert after, f"{mod.__name__}: a 1e-15 tolerance classifier in this consumer reads the same as the owner (the mutation did not bite)"


def test_the_four_eps_copy_does_not_redden_the_agreement_row_at_the_round_off_cosine(monkeypatch: pytest.MonkeyPatch) -> None:
    r"""``4 eps`` = 8.9e-16 is below ``9.5e-16``: the retired band read this cosine as genuine too, so this row is blind to it by design
    (the subnormal stub of the value row is the arm that reddens it)."""
    monkeypatch.setattr(mesh_axis, "half_range", H.banded_owner(4.0 * H.EPS))
    assert disagreements(H.nudged_product(9.5e-16)) == []


def test_face_outflow_ordinates_refuses_a_non_finite_cosine() -> None:
    r"""Today the selector accepts ``[nan, 0.5]`` and ``[inf, -0.5]`` and returns ``[1]`` and ``[0]``; the owner refuses them."""
    for cosines in ([np.nan, 0.5], [np.inf, -0.5]):
        with pytest.raises(ValueError, match="non-finite direction cosine"):
            face_outflow_ordinates(_SLAB, Face(0, +1), H.CosineStub(cosines))
