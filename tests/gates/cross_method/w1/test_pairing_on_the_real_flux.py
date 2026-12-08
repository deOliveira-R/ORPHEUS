r"""G09d (row 16 of 7.10): the pairing on the real slab flux sum (N09 spec 3.7, 6.10).

On the sum of the in-tree ``slab_dd_p1`` problem (bulk and two trace summands): the Klein law on eight spaces (the flux, importance, source, response and their duals) over every subset of ``{angular, spatial}``; the partners
(``DualPairing(importance, {angular}).right == source``, ``DualPairing(response, {angular}).right == flux``); the integral law R15n on the bulk summand (``DualPairing(bulk.dual().riesz(on), on).covector(L.unit)`` is
``bulk.integral``, values bytewise and space equal); the value against the leaf-walk oracle on 60 draws; and ``flat_on`` on the sum against the leaf walk, bytewise.

Reading at the base tip ``e03c2a741``: red, ``ModuleNotFoundError: No module named 'orpheus.numerics.pairing'``. Exact on any host.
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _pairing_real as real
from tests.gates.numerics.w1 import _pairing_probe as pr
from tests.gates.numerics.w1._pairing_probe import ANG

pytestmark = pytest.mark.foundation


def _spaces() -> dict[str, object]:
    fs = real.four()
    return {"flux": fs.flux, "importance": fs.importance, "source": fs.source, "response": fs.response}


def test_row16_the_klein_law_on_the_real_sum() -> None:
    spaces = _spaces()
    pop = [s for s in spaces.values()] + [s.dual() for s in spaces.values()]  # type: ignore[attr-defined]
    cases = [(s, on) for s in pop for on in pr.subsets({"angular", "spatial"})]
    bad = [on for s, on in cases if s.riesz(on=on).dual() != s.dual().riesz(on=on)]  # type: ignore[attr-defined]
    assert len(cases) == 32 and not bad, f"{len(bad)} of {len(cases)} cases disagree"


@pytest.mark.verifies("spaces-pairing-derived")
def test_row16_the_partners_are_the_flux_and_the_source() -> None:
    cls, fs = pr.pairing_class(), real.four()
    assert cls(fs.importance, ANG).right == fs.source
    assert cls(fs.response, ANG).right == fs.flux


@pytest.mark.verifies("spaces-pairing-integral-law")
def test_row16_the_integral_law_on_the_bulk_summand() -> None:
    bulk = real.flux_space().summand("bulk")
    on = frozenset(bulk.formed_labels)
    left = bulk.dual().riesz(on=on)
    p = pr.pairing_class()(left, on)
    c = p.covector(left.unit)
    assert p.right == bulk
    assert c.values.tobytes() == np.asarray(bulk.integral.values).tobytes() and c.space == bulk.integral.space


@pytest.mark.verifies("spaces-pairing-value")
def test_row16_the_value_and_flat_on_on_the_real_sum() -> None:
    fs = real.four()
    imp = fs.importance
    p, g = pr.pairing_class()(imp, ANG), np.random.default_rng(23)
    bad = flat_bad = 0
    for _ in range(60):
        x, y = g.normal(size=imp.shape), g.normal(size=fs.source.shape)
        hand = pr.leafwise_flat_on(imp, x, ANG).reshape(imp.shape)
        bad += p(x, y) != float(np.sum(hand * y))
        flat_bad += np.asarray(imp.flat_on(x, ANG)).tobytes() != hand.tobytes()
    assert bad == 0, f"{bad} of 60 values differ from the packed sum of the leaf walk"
    assert flat_bad == 0, f"{flat_bad} of 60 flat_on results differ from the leaf walk"
