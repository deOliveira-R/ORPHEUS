r"""Shared builders of the S2b gates on the typed realized boundary operators (wave 2, slice S2b).

Not a test module (no ``test_`` prefix). Spec: ``.claude/plans/wave2_boundary_carve.md`` sections 2.6, 3 (laws L-A, L-E,
L-L) and 6.2 (S2b gates 4, 9, 13 to 20).

How this module reads the production modules
============================================

The three modules the accessors :func:`ro`, :func:`sn_table` and :func:`bc` return are imported at the top, as MODULES, and
their attributes are read at call time, so a monkeypatch of a module attribute reaches every gate (layer DAG ruling 27: an
import whose target is known when the test is written is an import statement, which the test-layer gate sees). Until
2026-10-26 they were imported by string at first use, because at the base tip of slice S2b ``import orpheus.transport``
raised ``ImportError`` and ``orpheus.sn.boundary.realized_operators`` did not exist; that reason ended with the slice.

What it builds
==============

* the trace ladder of a quadrature (:func:`trace_of`), the one place the layout incantation is written;
* the certified mirror permutation of a face (:func:`mirror_pairing`), through the production
  ``ordinate_pairing`` (the certification is L4's and is not under test here);
* the dense matrix of a realized face operator by unit vectors (:func:`dense`), and the reversal matrices of a
  slab face (:func:`reversal`), which the reciprocity law L-A (i) and the naturality law L-E read;
* :func:`asymmetric_trace`, the L-A (iv) fixture: a delegating quadrature proxy whose OUTFLOW-side weights are scaled,
  so the trace has ``M_+ != M_-`` (``[M]`` ``scratch/layer_dag/wave2_spec/_d3_trace_axes.py``: GL-8 scaled by 1.1 builds
  with ``M_+ = 0.5563404348779897`` and ``M_- = 0.5057640317072634``; the unperturbed trace has ``M_+ == M_-``).
"""

from __future__ import annotations

import types
from typing import Any

import numpy as np

from orpheus.sn.boundary import realized_operators, realizer
from orpheus.transport import boundary_conditions

#: The four quadratures of the B3.4c measurement, plus the S16 slab of laws L-A (i) and L-E, lazily built.
QUADRATURES: dict[str, Any] = {
    "gl8": lambda: _quad().gauss_legendre(n_ordinates=8),
    "gl16": lambda: _quad().gauss_legendre(n_ordinates=16),
    "product(2,4)": lambda: _quad().product(n_mu=2, n_phi=4),
    "ls6": lambda: _quad().level_symmetric(sn_order=6),
    "lebedev17": lambda: _quad().lebedev(17),
}


def quadrature_class() -> Any:
    """The ``Quadrature`` class (read at first use)."""
    return _quad()


def _quad() -> Any:
    from orpheus.numerics.quadrature import Quadrature

    return Quadrature


def ro() -> types.ModuleType:
    """``orpheus.sn.boundary.realized_operators`` (the file S2b adds)."""
    return realized_operators


def sn_table() -> Any:
    """``SN_REALIZERS``, the sealed SN realizer table."""
    return realizer.SN_REALIZERS


def bc() -> types.ModuleType:
    """``orpheus.transport.boundary_conditions`` (S2a)."""
    return boundary_conditions


def trace_of(quadrature: Any, faces: tuple[str, ...] = ("xmin", "xmax"), ng: int = 1, cell_shape: tuple[int, ...] = ()) -> Any:
    """The angular trace of ``quadrature`` over the faces ``faces`` (geometry-blind: the normals come from the keys)."""
    from tests.gates.sn._test_helpers import face_trace

    return face_trace(quadrature, faces, ng, cell_shape)


def method_space(quadrature: Any, trace: Any) -> Any:
    """The SN method space over ``trace`` (what ``realize`` receives as ``space``; the face travels in the site)."""
    from tests.gates.sn._test_helpers import method_space_over

    return method_space_over(quadrature, trace)


def method_of(quadrature: Any, faces: tuple[str, ...] = ("xmin", "xmax")) -> Any:
    """The SN method space of ``quadrature`` over the trace of ``faces``."""
    return method_space(quadrature, trace_of(quadrature, faces))


def site(face: str, *, curved: bool = False, dimension: int = 1) -> Any:
    """The ``FaceSite`` of a Cartesian face, or of a radial body's outer face when ``curved``."""
    from orpheus.geometry import CoordSystem

    return bc().FaceSite(face, CoordSystem.CYLINDRICAL if curved else CoordSystem.CARTESIAN, dimension)


def mirror_pairing(quadrature: Any, face: str, dimension: int = 1) -> Any:
    """The certified mirror permutation of ``face``'s own plane (``ordinate_pairing`` of ``mirror_motion``)."""
    from orpheus.geometry.deck import mirror_motion
    from orpheus.geometry.faces import AXIS_NAMES, face_normal
    from orpheus.numerics.quadrature.ordinate_pairing import ordinate_pairing

    axis, _ = face_normal(face)
    return ordinate_pairing(quadrature, mirror_motion(AXIS_NAMES[axis], dimension))


def identity_pairing(quadrature: Any) -> Any:
    """The identity permutation: what the translation wrap's image carries (a translation moves no direction)."""
    from orpheus.geometry.transformation import Permutation

    return Permutation(np.arange(int(quadrature.n_ordinates)))


def scaled_ordinate_permutation(alpha: float, permutation: Any, face: str, partner: str, method: Any) -> Any:
    """``ScaledOrdinatePermutation(alpha, permutation, face, partner, method)``: the ONE place the constructor is spelled by
    keyword, so a ratified rename of ``permutation`` (rider (b): a certified ``OrdinatePairing``) is a one-line edit here."""
    return ro().ScaledOrdinatePermutation(alpha=alpha, permutation=permutation, face=face, partner=partner, method=method)


def n_outflow(method: Any, face: str) -> int:
    return int(len(method.half_range(face).outflow.indices))


def dense(op: Any, n_outflow_rows: int) -> np.ndarray:
    """The dense ``(n_inflow, n_outflow)`` matrix of a realized face operator, by unit vectors of ``Gamma_+``."""
    return np.stack([np.asarray(op.apply(np.eye(n_outflow_rows)[j])) for j in range(n_outflow_rows)], axis=1)


def positive_outflow(n: int, seed: int = 1234) -> np.ndarray:
    """A positive, non-uniform vector on ``Gamma_+`` (the synthetic outflow of the ratio gate)."""
    return 0.5 + np.random.default_rng(seed).random(n)


def trace_weights(method: Any, face: str) -> tuple[np.ndarray, np.ndarray]:
    """``(w |mu| on Gamma_+, w |mu| on Gamma_-)``: the angular factor's form on the two half-traces the method space hands (read, never re-derived)."""
    from orpheus.numerics.trace import face_form_weights

    return (
        np.asarray(face_form_weights(method.outflow(face)), dtype=float),
        np.asarray(face_form_weights(method.inflow(face)), dtype=float),
    )


def reversal(quadrature: Any, method: Any, face: str) -> np.ndarray:
    r"""The slab's time reversal :math:`\mu \to -\mu` from ``Gamma_-(face)`` to ``Gamma_+(face)``, as an
    ``(n_out, n_in)`` permutation matrix: entry ``[k, j]`` is 1 iff outflow ordinate ``k`` has the direction cosine
    opposite to inflow ordinate ``j``. Built by matching the cosines (``mean_axis_cosine``), not from the realizer.
    """
    mu = np.asarray(quadrature.mean_axis_cosine(0), dtype=float)
    out_ix = np.asarray(method.half_range(face).outflow.indices)
    in_ix = np.asarray(method.half_range(face).inflow.indices)
    r = np.zeros((out_ix.size, in_ix.size))
    for j, g in enumerate(in_ix):
        k = int(np.argmin(np.abs(mu[out_ix] + mu[g])))
        if abs(mu[out_ix[k]] + mu[g]) > 1e-14:
            raise AssertionError(f"no reversed partner for ordinate {int(g)} on {face}")
        r[k, j] = 1.0
    return r


def reciprocity_defect(b: np.ndarray, quadrature: Any, method: Any, face: str) -> float:
    r""":math:`\max |M_+^{-1} B^{\mathsf T} M_- - P_{\rm rev} B P_{\rm rev}|` (law L-A (i)): zero for a reciprocal
    response, with ``M_\pm`` the half-space metrics and ``P_rev`` the slab reversal."""
    m_out, m_in = trace_weights(method, face)
    p = reversal(quadrature, method, face)
    left = b.T * (m_in[None, :] / m_out[:, None])  # the metric ratio first: 1.0 exactly where the paired weights are bit-equal
    right = p @ b @ p
    return float(np.max(np.abs(left - right)))


def asymmetric_trace(scale: float = 1.1) -> tuple[Any, Any]:
    """``(proxy_quadrature, trace)`` with the OUTFLOW side of ``xmax`` scaled by ``scale`` (``M_+ != M_-``), law L-A (iv)."""
    from orpheus.numerics.tangential import half_range

    base = QUADRATURES["gl8"]()
    weights = np.array(base.weights, dtype=float)
    weights[np.asarray(half_range(base, 0, sign=+1).outflow.indices)] *= scale

    from orpheus.numerics.measure import DiscreteMeasure

    scaled = DiscreteMeasure(nodes=base.measure.nodes, weights=weights, support=base.measure.support)

    class Proxy:
        def __init__(self) -> None:
            self.weights = weights
            self.measure = scaled

        def __getattr__(self, name: str) -> Any:
            return getattr(base, name)

    proxy = Proxy()
    return proxy, trace_of(proxy)
