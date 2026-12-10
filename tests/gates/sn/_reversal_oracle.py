r"""The hand statement of direction reversal on a 2-D Cartesian mirror box (N10c rows C13, C14, S15d): not a gate file.

Everything here is read from the raw edges of the problem's axes and the direction vectors of its quadrature, never from ``FaceSpec.measure``, a space's metric or
``HalfRange``. The flat chart is the full field's: the bulk ``(ordinate, group, *cells)`` then the trace's face slots in layout order, each ``(ordinate, group, *face cells)``.

* ``bulk_measure`` / ``trace_measure``: the hand diagonal ``V w_n`` on the bulk and ``|Ω·n_f| w_n A_f`` on the trace.
* ``outward_sign``: ``σ = sign(Ω_n · n_f)`` per trace slot (``n_f`` the outward normal of the face read from its key).
* ``permutation``: the ordinate reversal ``P`` (``Ω_n -> -Ω_n`` at the same cell or face cell) as an index map of the flat chart.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from orpheus.geometry.faces import face_normal


@dataclass(frozen=True)
class ReversalHand:
    n_bulk: int
    bulk_weight: NDArray  # V w_n, flat bulk
    sigma: NDArray        # sign(Ω·n_f), flat trace (0 on a tangential ordinate)
    cosine: NDArray       # |Ω·n_f| w_n, flat trace
    area: NDArray         # A_f, flat trace
    perm: NDArray         # reversal index map of the whole flat chart: (P x)[i] = x[perm[i]]

    def __post_init__(self) -> None:
        if not (self.sigma.shape == self.cosine.shape == self.area.shape):
            raise ValueError("the trace arrays of a ReversalHand share one shape")
        if sorted(self.perm.tolist()) != list(range(self.n_bulk + self.sigma.size)):
            raise ValueError("the reversal map is not a permutation of the flat chart")


def reversal_hand(sn) -> ReversalHand:
    quad = sn.quad
    weights = np.asarray(quad.weights, dtype=float)
    directions = np.stack([np.asarray(quad.mu_x, float), np.asarray(quad.mu_y, float), np.asarray(quad.mu_z, float)], axis=1)
    n_ord = weights.size
    widths = [np.diff(np.asarray(axis.edges, dtype=float)) for axis in sn.axes]
    volume = widths[0]
    for width in widths[1:]:
        volume = np.multiply.outer(volume, width)
    bulk_shape = tuple(int(s) for s in sn.full_field_space.summand("bulk").shape)
    ng = bulk_shape[1]
    bulk_weight = np.broadcast_to(weights.reshape((n_ord, 1) + (1,) * volume.ndim) * volume[None, None], bulk_shape).ravel()
    reverse = np.array([int(np.argmin(np.linalg.norm(directions + directions[i], axis=1))) for i in range(n_ord)])
    if np.max(np.linalg.norm(directions + directions[reverse], axis=1)) > 1e-14 or len(set(reverse.tolist())) != n_ord:
        raise ValueError("the ordinate reversal of this quadrature is not a permutation")
    n_bulk = int(np.prod(bulk_shape))
    trace = sn.angular_trace
    n_trace = int(trace.n_coordinates)
    sigma, cosine, area = np.zeros(n_trace), np.zeros(n_trace), np.zeros(n_trace)
    perm = np.arange(n_bulk + n_trace)
    cells = int(np.prod(bulk_shape[2:]))
    perm[:n_bulk] = (reverse[:, None] * ng * cells + np.arange(ng * cells)[None, :]).ravel()
    for face, slot in trace.layout.blocks.items():
        axis, out = face_normal(face)
        index = np.arange(n_trace)[slot.region].reshape(slot.shape)
        perm[n_bulk + index.ravel()] = n_bulk + index[reverse].ravel()
        c = out * directions[:, axis]
        transverse = [widths[k] for k in range(len(widths)) if k != axis]
        face_area = transverse[0]
        for width in transverse[1:]:
            face_area = np.multiply.outer(face_area, width)
        lead = (slice(None),) + (None,) * (len(slot.shape) - 1)
        sigma[slot.region] = np.broadcast_to(np.sign(c)[lead], slot.shape).ravel()
        cosine[slot.region] = np.broadcast_to((np.abs(c) * weights)[lead], slot.shape).ravel()
        area[slot.region] = np.broadcast_to(face_area[None, None], slot.shape).ravel()
    return ReversalHand(n_bulk, bulk_weight, sigma, cosine, area, perm)
