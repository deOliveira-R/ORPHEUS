"""G4u (W2a A5b): the feeder reads every object the door's stop rule ranges over, on an input with a nonzero image.

``tools/ontology/w2_adjoint_feeder.py``. The population is A0's; the objects are the 32 the fold leaves ``UNDECIDED`` and the 20 moment kernels of the ``angular`` arm.
"""

from __future__ import annotations

import functools

import numpy as np
import pytest

from orpheus.numerics.identification import WHOLE, LabelIdentification
from tests._harness import operator_ends as OE
from tools.ontology import w2_adjoint_feeder as F
from tools.ontology.w2_adjoint_census import undecided_atoms

_ANGULAR = LabelIdentification(frozenset({"angular"}))


@functools.cache
def population() -> OE.Population:
    return OE.build_population()


pytestmark = pytest.mark.foundation


@pytest.mark.parametrize(
    "objects,d,expected",
    [
        (lambda: undecided_atoms(population().instances), WHOLE, (32, 21, 11)),
        (lambda: F.moment_kernels(population()), _ANGULAR, (20, 14, 6)),
    ],
    ids=["the undecided set, whole arm", "the moment kernels, angular arm"],
)
def test_g4u_every_object_is_read_on_an_input_with_a_nonzero_image(objects, d, expected) -> None:
    """``expected`` is (objects, read on their own problem, read on the companion). A zero image measures nothing and is not counted as a reading. The 6 kernels of the angular arm read on the
    companion are the (n,2n) kernel ``loss._blocks[0][0]._terms[2][1].full_transfer_kernel`` of sn_slab, sn_sphere, sn_cylinder, sn_box, sn_slab_anisotropic and sn_box_p1, whose (n,2n) data is zero."""
    instances = objects()
    result = F.tally(population(), instances, d)
    assert [(r.cls, r.path, r.errors[:1]) for r in result.unread] == []
    assert (len(instances), len(result.read), len(result.companion)) == expected
    assert result.worst <= 1e-12


def test_g4u_the_companion_carries_a_nonzero_n2n_table_at_both_orders() -> None:
    problem = population().seeds["sn_box_p1"].obj
    assert F.zero_by_data(problem)
    other = F.companion_problem(problem)
    assert not F.zero_by_data(other)
    assert [[bool(np.count_nonzero(t.toarray())) for t in m.Sig2] for m in other.materials.values()] == [[True, True]] * len(other.materials)


def test_g4u_an_object_whose_image_is_zero_on_every_draw_is_not_counted_as_read() -> None:
    V = OE._space1([1.0, 2.0, 0.0])
    planted = [OE.Instance("_DenseOp", f"planted.{name}", "planted", False, None, OE._DenseOp(M, V, V)) for name, M in (("zero", np.zeros((3, 3))), ("nonzero", OE._MK))]
    result = F.tally(population(), planted, WHOLE)
    assert [r.path for r in result.read] == ["planted.nonzero"] and [r.path for r in result.unread] == ["planted.zero"]


class _DoubledTranspose(OE._DenseOp):
    """A dense operator whose transpose is twice its matrix's: its adjoint is not the adjoint."""

    def apply_transpose(self, x):
        return 2.0 * super().apply_transpose(x)


def test_g4u_the_reading_fails_an_operator_whose_adjoint_is_wrong() -> None:
    V = OE._space1([1.0, 2.0, 0.0])
    planted = [OE.Instance("_DoubledTranspose", "planted.wrong", "planted", False, None, _DoubledTranspose(OE._MK, V, V))]
    result = F.tally(population(), planted, WHOLE)
    assert [r.path for r in result.read] == ["planted.wrong"] and result.worst > 1e-3
