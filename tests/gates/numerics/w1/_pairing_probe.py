r"""Spaces, hand oracles and populations the N09 gates share (spec 7.10). Not a test module: every function RETURNS data and none asserts.

``python -O`` strips a bare ``assert`` of a helper, so the collected test files assert. The class under test is read at call time through ``pairing_class()`` (every N09 gate file calls it as
``_pairing_probe.pairing_class()``), so that on a tree without ``orpheus.numerics.pairing`` a gate row fails in its body and the file collects.

The weights ``W`` are the angular form of ``_pair_probe.ANGULAR`` typed by hand: no oracle reads a form from a space.
"""

from __future__ import annotations

import itertools
from typing import Any, Iterator

import numpy as np

from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.declaration import Coord
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Factor, Subquotient, Variance
from orpheus.numerics.space import TensorSpace
from tests.gates.numerics.w1 import _pair_probe as pp
from tests.gates.numerics.w1._pair_probe import D, F, I, M, fn3, trial3
from orpheus.geometry.face import Face

W = np.array((0.7, 1.3, 0.45, 2.1))
ANG: frozenset[str] = frozenset({"angular"})


def pairing_class() -> Any:
    """The class under test, imported at call time (so the files collect without the module)."""
    from orpheus.numerics.pairing import DualPairing

    return DualPairing


def pairing_module_source() -> str:
    """The text of ``orpheus/numerics/pairing.py``, read at call time."""
    import inspect

    return inspect.getsource(inspect.getmodule(pairing_class()))


def sum_of(space: Any) -> DirectSumSpace:
    """``bulk (+) trace(xmin (+) xmax)``: the shape of the production flux sum, every leaf ``space``."""
    return DirectSumSpace.of_pairs((("bulk", space), ("trace", DirectSumSpace.of_pairs(((Face(0, -1), space), (Face(0, +1), space))))))


def hetero_sum() -> DirectSumSpace:
    """A sum whose leaves hold different label sets: bulk has (angular, energy, spatial), trace (angular, energy)."""
    return DirectSumSpace.of_pairs((("bulk", fn3()), ("trace", fn3().sub("angular", "energy"))))


def mixed_sums() -> tuple[DirectSumSpace, DirectSumSpace]:
    """An integrated leaf and a density leaf on the same label, in the two orders."""
    integrated = pp.tensor(M, (pp.ANGULAR,), I)
    density = pp.tensor(M, (pp.ANGULAR,), D)
    return (
        DirectSumSpace.of_pairs((("a", integrated), ("b", density))),
        DirectSumSpace.of_pairs((("a", density), ("b", integrated))),
    )


def quotient_spaces(chart: Any = D) -> list[TensorSpace]:
    """``Diag(1,2,3,4)`` with the subquotient ``V / Coord{3}``, as a function and as a measure, in ``chart`` (density by default)."""
    axis = pp.diag_axis("a", (1.0, 2.0, 3.0, 4.0))
    sk = Subquotient(Coord(4, (0, 1, 2, 3)), Coord(4, (3,)))
    return [TensorSpace.of_axes(Factor(axis, Variance(k, chart), sk)) for k in (F, M)]


def leaves(space: Any) -> Iterator[Any]:
    if isinstance(space, DirectSumSpace):
        for _, child in space.summands:
            yield from leaves(child)
    else:
        yield space


def subsets(labels: Any) -> list[frozenset[str]]:
    items = sorted(labels)
    return [frozenset(c) for n in range(len(items) + 1) for c in itertools.combinations(items, n)]


def klein_population() -> list[Any]:
    """The 18 spaces of the Klein law row: nine bases and their duals."""
    t, f = trial3(), fn3()
    bases = [t, f, *quotient_spaces(), sum_of(f), sum_of(t.dual().riesz(on=ANG)), pp.nested(pp.two(t)), DirectSumSpace.of_pairs((("only", t),)), hetero_sum()]
    return [s for b in bases for s in (b, b.dual())]


def formed_of(space: Any) -> frozenset[str]:
    return frozenset().union(*(leaf.formed_labels for leaf in leaves(space)))


def leafwise_leaf_flat_on(leaf: Any, x: Any, labels: frozenset[str]) -> np.ndarray:
    """``leaf.flat_on(x, labels & its labels)`` of one tensor leaf (the whole-leaf identity where it holds none)."""
    held = labels & leaf.factor_labels()
    part = np.asarray(x).reshape(leaf.shape)
    return np.asarray(leaf.flat_on(part, held)).reshape(-1) if held else part.reshape(-1)


def leafwise_flat_on(space: Any, flat: Any, labels: frozenset[str]) -> np.ndarray:
    """Leaf-by-leaf packed ``flat_on``, written from the leaves (the sum's own ``flat_on`` is not read). It is a RE-COMPOSITION: the leaf arithmetic is the production ``TensorSpace.flat_on``'s and the packing is
    the production layout's, so a gate that compares with it pins the label routing and the packed order and not the leaf arithmetic; the independent oracles are the hand weights (``hand_angular``, ``W``)."""
    if isinstance(space, DirectSumSpace):
        parts = space.unpack(flat)
        return space.pack({n: leafwise_flat_on(s, parts[n], labels).reshape(s.shape) for n, s in space.summands})
    return leafwise_leaf_flat_on(space, flat, labels)


def hand_angular(space: Any, x: Any) -> np.ndarray:
    """The angular weights typed by hand applied leaf by leaf: ``W * x`` on the first axis of every leaf that holds ``angular`` first."""
    if isinstance(space, DirectSumSpace):
        parts = space.unpack(np.asarray(x).reshape(-1))
        return space.pack({n: hand_angular(s, parts[n]).reshape(s.shape) for n, s in space.summands})
    arr = np.asarray(x).reshape(space.shape)
    return (W.reshape((4,) + (1,) * (arr.ndim - 1)) * arr).reshape(-1)
