r"""The production spaces and the hand oracles the N11a cross-method gates share (spec 7.12). Not a test module: every function RETURNS data or raises, and none is collected.

The three hubs (``python -O`` strips a bare ``assert`` of a helper, so this module raises): the SN slab ``slab_dd_p1`` of ``tests/gates/cross_method/_source_chart_cases.py``, the diffusion slab mesh of the
same module, and ``HomogeneousProblem(get_mixture("A", "2g"))``. The seven production energy-bearing spaces of G11d are named ``sn.bulk``, ``sn.full``, ``sn.trace``, ``dm.bulk``, ``dm.full``, ``dm.trace``
and ``hp`` (one trace leaf is the face ``xmin``); the four tensor ones are ``sn.bulk``, ``sn.trace``, ``dm.bulk`` and ``hp`` plus ``dm.trace`` (five), the two sums ``sn.full`` and ``dm.full``.

The hand diagonal of a space is written from the fixture's own data and never from a metric of the space under test: the quadrature weights ``sn.quad.weights``, the cell volumes ``sn.volumes`` and
``dm.volumes``, the cosine form of a face from ``_trace_gate_fixtures.hand_flat_weight`` and the area ``g_face_area`` (a slab face has area 1), the hemispheric trace of the diffusion slab (a moment slot of two
entries with the form ``Diag(1)``, a statement of the fixture) and the 0-D pose (one cell of volume 1). The energy slot is formless and carries weight one. ``hand(name)`` returns the flat diagonal in slot order
and the number ``k`` of formed factors per coordinate, which is the ``k`` of the tolerance rule (``2 k eps`` for an elementwise product of ``k`` diagonals).

Instances are cached for the process: a battery that patches production installs its patch at ``pytest_configure``, before the first call, so the cached spaces are born patched.
"""

from __future__ import annotations

import functools
import warnings
from typing import Any

import numpy as np

EPS = float(np.finfo(float).eps)
SPACE_NAMES = ("sn.bulk", "sn.full", "sn.trace", "dm.bulk", "dm.full", "dm.trace", "hp")
TENSOR_NAMES = ("sn.bulk", "sn.trace", "dm.bulk", "dm.trace", "hp")
SUM_NAMES = ("sn.full", "dm.full")
BULK_NAMES = ("sn.bulk", "dm.bulk", "hp")


@functools.cache
def sn() -> Any:
    from tests.gates.cross_method import _source_chart_cases as cc

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cc.problems()["slab_dd_p1"]()


@functools.cache
def dm() -> Any:
    from orpheus.diffusion.augmented_mesh import DiffusionMesh
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from tests.gates.cross_method import _source_chart_cases as cc

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mesh = cc._slab_mesh()
        return DiffusionMesh.from_material_mesh(MaterialMesh(mesh, cc._mixtures()), boundary_conditions=cc._conditions(mesh))


@functools.cache
def hp() -> Any:
    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.homogeneous.solver import HomogeneousProblem

    return HomogeneousProblem(get_mixture("A", "2g"))


def space(name: str) -> Any:
    if name == "sn.bulk":
        return sn().full_field_space.summand("bulk")
    if name == "sn.full":
        return sn().full_field_space
    if name == "sn.trace":
        return sn().full_field_space.leaf("trace", "xmin")
    if name == "dm.bulk":
        return dm().full_field_space.summand("bulk")
    if name == "dm.full":
        return dm().full_field_space
    if name == "dm.trace":
        return dm().full_field_space.leaf("trace", "xmin")
    if name == "hp":
        return hp().space
    raise KeyError(name)


def is_sum(V: Any) -> bool:
    return hasattr(V, "summands")


def leaves(V: Any) -> list[Any]:
    """The tensor leaves of a space in the depth-first order of its flat coordinates."""
    if is_sum(V):
        return [leaf for _, s in V.summands for leaf in leaves(s)]
    return [V]


def n_coordinates(V: Any) -> int:
    return int(V.n_coordinates)


# ----------------------------------------------------------------------------------------------------------------------------------------------------------------------
# The hand oracles
# ----------------------------------------------------------------------------------------------------------------------------------------------------------------------


def _sn_face(key: str) -> tuple[np.ndarray, int]:
    """The hand diagonal of an SN trace leaf of the slab (angular half, energy; the spatial slot has no cells), ``(|c| w) * A_f``, and ``k = 2``."""
    from tests.gates.cross_method.w1 import _trace_gate_fixtures as g
    from tests.gates.sn._test_helpers import g_face_area

    p = sn()
    shape = (len(p.quad.weights), p.ng)
    form = g.hand_flat_weight(p.quad, key, shape).reshape(shape)
    return form * float(np.asarray(g_face_area(p, key))), 2


def _leaf_hand(name: str, V: Any, face: str = "xmin") -> tuple[np.ndarray, np.ndarray]:
    """``(diagonal, k)`` of one tensor leaf of the production space ``name``, in the shape of ``V``."""
    if name.startswith("sn.bulk") or name == "sn.bulk":
        p = sn()
        w = np.asarray(p.quad.weights, dtype=float)
        vol = np.asarray(p.volumes, dtype=float)
        return w[:, None, None] * np.ones((1, p.ng, 1)) * vol[None, None, :], np.full(V.shape, 2)
    if name == "sn.trace":
        diag, k = _sn_face(face)
        return diag, np.full(V.shape, k)
    if name == "dm.bulk":
        p = dm()
        return np.ones((p.ng, 1)) * np.asarray(p.volumes, dtype=float)[None, :], np.full(V.shape, 1)
    if name == "dm.trace":
        return np.ones(V.shape), np.full(V.shape, 2)
    if name == "hp":
        return np.ones(V.shape), np.full(V.shape, 1)
    raise KeyError(name)


def hand(name: str) -> tuple[np.ndarray, np.ndarray]:
    """``(diagonal, k)`` flat in slot order of the production space ``name`` (a sum: the leaves' in depth-first order)."""
    V = space(name)
    if name == "sn.full":
        parts = [_leaf_hand("sn.bulk", space("sn.bulk")), *[(lambda d, k: (d, np.full(d.shape, k)))(*_sn_face(f)) for f in ("xmin", "xmax")]]
    elif name == "dm.full":
        parts = [_leaf_hand("dm.bulk", space("dm.bulk")), *[_leaf_hand("dm.trace", s) for s in leaves(V.summand("trace"))]]
    else:
        parts = [_leaf_hand(name, V)]
    diag = np.concatenate([np.asarray(d, dtype=float).reshape(-1) for d, _ in parts])
    k = np.concatenate([np.asarray(kk).reshape(-1) for _, kk in parts])
    if diag.size != V.n_coordinates:
        raise ValueError(f"{name}: the hand diagonal has {diag.size} entries, the space {V.n_coordinates}")
    return diag, k


def draws(V: Any, n: int = 5, seed: int = 11) -> list[np.ndarray]:
    """``n`` seeded POSITIVE arrays of the shape of ``V`` (positive, so that a sum of ``n`` terms obeys the ``2 (n + k) eps`` bound with no cancellation)."""
    rng = np.random.default_rng(seed)
    return [0.5 + rng.random(tuple(V.shape)) for _ in range(n)]


def signed_draws(V: Any, n: int = 5, seed: int = 12) -> list[np.ndarray]:
    rng = np.random.default_rng(seed)
    return [rng.standard_normal(tuple(V.shape)) for _ in range(n)]


def within(got: Any, want: Any, bound: Any) -> tuple[bool, float]:
    """``(all |got - want| <= bound * |want|, worst ratio)``: the relative tolerance of an elementwise product, ``bound`` a scalar or an array."""
    g, w = np.asarray(got, dtype=float).reshape(-1), np.asarray(want, dtype=float).reshape(-1)
    b = np.broadcast_to(np.asarray(bound, dtype=float), w.shape)
    err = np.abs(g - w)
    scale = b * np.abs(w)
    ok = bool(np.all(err <= scale))
    worst = float(np.max(np.where(scale > 0, err / np.where(scale > 0, scale, 1.0), np.where(err > 0, np.inf, 0.0))))
    return ok, worst
