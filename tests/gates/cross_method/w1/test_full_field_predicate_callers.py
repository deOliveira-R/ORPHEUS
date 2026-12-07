r"""The two energy-binding callers branch on ``is_full_field`` and catch nothing: a full field whose bulk is a sum is refused, not read as "not a full field" (N07 spec 6.8, ruling R24).

``_admit_plain_scalar_ends`` (the plain-scalar admission of the energy bindings) and ``MultiplicationOperator.__post_init__`` once asked "is this end the full field?" by catching the ``TypeError`` of
``bulk_and_trace``; that swallowed the second refusal of the door (a ``(bulk, trace)`` sum whose bulk summand is itself a sum). Each now asks ``is_full_field`` and reads the bulk only on a yes,
so the bulk refusal reaches the caller's caller. Witnesses, one row per caller and per leg:

* a sum labelled ``(bulk, trace)`` whose bulk is itself a sum raises the bulk refusal ("needs the bulk summand of the full field to be a tensor space") at BOTH callers;
* a sum with other labels takes the "not a full field" branch at both: ``_admit_plain_scalar_ends`` refuses it as not a tensor space (without the lift's message), ``MultiplicationOperator`` raises its own
  "not the full field" refusal;
* a sum with other labels and flat size ``ng`` is refused at ``IsotropicScattering``, ``IsotropicN2N`` and ``IsotropicFission`` (R31; ``_plain_scalar_end``), where the leading-axis check alone admitted it;
* the predicate itself reads ``True`` on a ``(bulk, trace)`` sum whatever its bulk, and ``False`` on a sum with other labels, on a tensor space and on a ray instance.

First red: on commit 3 of N07 (``d8c95821b``), where the callers catch ``TypeError``, the two refusal rows read the "not a full field" branch (the bulk refusal is swallowed), and the predicate rows fail on the import;
on ``ce060f4e8`` (this file copied onto an export of it) 4 of 6 rows read red: the admission row (a sum with other labels and flat size ``ng`` is admitted) and the energy-binding row on each of the three classes (the sum is admitted: DID NOT RAISE).
Source mutations, each made on a copy of the tree outside every repository and run on this file (`[M]` the build of the fix on commit 4): the swallow re-introduced in ``_plain_scalar_end`` (1 of 6 rows red:
the admission row), the swallow in ``MultiplicationOperator.__post_init__`` (1 of 6: the multiplier row), a predicate that ignores the labels (6 of 6), a predicate that also reads the bulk's type (3 of 6: the predicate
row and both refusal rows), and a ``_plain_scalar_end`` without its sum arm (4 of 6: the energy-binding row on each of the three classes and the admission row). The earlier file's fourth row patched ``is_full_field`` to
``False`` in the two caller modules; no source mutation reddened it, so it was deleted. Exact on any host.
"""

from __future__ import annotations

import numpy as np
import pytest

pytestmark = pytest.mark.foundation

BULK_REFUSAL = "needs the bulk summand of the full field to be a tensor space"


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def spaces():
    r"""``(tensor, full_bad, other)``: a tensor space, the ``(bulk, trace)`` sum whose bulk is a sum, and a sum with the labels ``(x, y)``."""
    from orpheus.numerics.direct_sum import BULK, TRACE, DirectSumSpace
    from tests.gates.numerics.w1 import _tensor_probe as tp

    a, b = tp.triple_space(), tp.triple_space((0.4, 1.1, 0.7, 1.6))
    full_bad = DirectSumSpace.of_pairs(((BULK, DirectSumSpace.of_pairs((("s0", a), ("s1", b)))), (TRACE, a)))
    other = DirectSumSpace.of_pairs((("x", a), ("y", b)))
    return a, full_bad, other


def energy_binding_stub(domain, codomain):
    r"""An object with the two ends and a class name, which is all ``_admit_plain_scalar_ends`` reads of its operator."""

    class StubBinding:
        pass

    stub = StubBinding()
    stub.domain, stub.codomain = domain, codomain  # type: ignore[attr-defined]
    return stub


def multiplier(domain):
    from tests.gates.transport._phase_space_cases import slab_mesh
    from orpheus.transport.fields.cross_section_field import CrossSectionField
    from orpheus.transport.operators.multiplication_operator import MultiplicationOperator

    mesh = slab_mesh()
    sigma = 0.3 + np.zeros((2, *mesh.spatial_shape))
    return MultiplicationOperator(coefficient=CrossSectionField(values=sigma, space=mesh.bulk_space), domain=domain, codomain=domain)


def test_the_predicate_reads_the_labels_and_nothing_else() -> None:
    from orpheus.numerics.direct_sum import BULK, TRACE, INTERIOR, BOUNDARY, DirectSumSpace, is_full_field

    a, full_bad, other = spaces()
    full_ok = DirectSumSpace.of_pairs(((BULK, a), (TRACE, a)))
    ray = DirectSumSpace.of_pairs(((INTERIOR, a), (BOUNDARY, a)))
    _require(is_full_field(full_ok) is True, "a (bulk, trace) sum with a tensor bulk does not read as a full field")
    _require(is_full_field(full_bad) is True, "a (bulk, trace) sum whose bulk is a sum does not read as a full field (the predicate reads the labels only)")
    for name, space in (("a sum with other labels", other), ("a ray instance", ray), ("a tensor space", a)):
        _require(is_full_field(space) is False, f"{name} reads as a full field")


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_full_field_predicate_callers.py::test_the_predicate_reads_the_labels_and_nothing_else")
def test_the_plain_scalar_admission_does_not_swallow_the_bulk_refusal() -> None:
    from orpheus.transport.operators.isotropic_transfer import _admit_plain_scalar_ends

    a, full_bad, other = spaces()
    with pytest.raises(TypeError, match=BULK_REFUSAL):
        _admit_plain_scalar_ends(energy_binding_stub(full_bad, full_bad), 2)
    with pytest.raises(TypeError, match="of an energy binding is a tensor space") as caught:
        _admit_plain_scalar_ends(energy_binding_stub(other, other), 2)
    _require("composite" not in str(caught.value) and BULK_REFUSAL not in str(caught.value), f"a sum with other labels is read as a full field: {caught.value}")


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_full_field_predicate_callers.py::test_the_predicate_reads_the_labels_and_nothing_else")
def test_the_multiplier_does_not_swallow_the_bulk_refusal() -> None:
    _, full_bad, other = spaces()
    with pytest.raises(TypeError, match=BULK_REFUSAL):
        multiplier(full_bad)
    with pytest.raises(TypeError, match="is a direct sum that is not the full field") as caught:
        multiplier(other)
    _require(BULK_REFUSAL not in str(caught.value), f"a sum with other labels meets the bulk refusal: {caught.value}")


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_full_field_predicate_callers.py::test_the_predicate_reads_the_labels_and_nothing_else")
@pytest.mark.parametrize("class_name", ["IsotropicScattering", "IsotropicN2N", "IsotropicFission"])
def test_a_sum_that_is_not_a_full_field_is_no_end_of_an_energy_binding(class_name: str) -> None:
    r"""A direct sum with labels other than ``(bulk, trace)`` whose flat size equals ``ng`` is refused at each energy binding (R31).

    Its leading extent is ``ng``, so the leading-axis check alone admits it (it did before ``_plain_scalar_end``); the sum is refused by arm, as not a tensor space."""
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.factor import Kind, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.space import TensorSpace
    from orpheus.transport.operators import isotropic_transfer as it
    from tests.gates.transport._phase_space_cases import slab_mesh

    mat_xs = slab_mesh().mat_xs
    one = TensorSpace.declared("one", (1,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    two = TensorSpace.declared("two", (1,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    flat = DirectSumSpace.of_pairs((("x", one), ("y", two)))
    _require(int(flat.shape[0]) == mat_xs.ng, f"the witness sum has leading extent {flat.shape[0]}, not ng={mat_xs.ng}: the row would not reach the admission it guards")
    with pytest.raises(TypeError, match="of an energy binding is a tensor space"):
        getattr(it, class_name).from_material_xs(mat_xs, space=flat)


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_full_field_predicate_callers.py::test_the_predicate_reads_the_labels_and_nothing_else")
@pytest.mark.parametrize("owner", ["IsotropicScattering", "IsotropicN2N", "IsotropicFission"])
@pytest.mark.parametrize("end", ["domain", "codomain"])
def test_the_lift_refusal_reads_as_it_always_did(owner: str, end: str) -> None:
    r"""The WHOLE message of the full-field refusal is pinned, not its substring ``BulkLift`` (qa of commit 5, F3; R33): a full field whose bulk is a tensor space, bound as an end of an energy binding, is refused with the sentence
    below, written here from the definitions. Population: 3 owners times 2 ends. Mutation (`[M]` qa, a copy of the module): "an energy" to "one energy" in the message reddens it, where the substring pin stayed green.
    Exact on any host: a string."""
    from orpheus.numerics.direct_sum import BULK, TRACE, DirectSumSpace
    from orpheus.transport.operators.isotropic_transfer import _plain_scalar_end

    a, _, _ = spaces()
    full = DirectSumSpace.of_pairs(((BULK, a), (TRACE, a)))
    expected = (
        f"{owner} binds the plain scalar space; its {end} is the composite {full!r}. The composite action of an energy binding is the lift's — build "
        f"BulkLift({owner}(..., domain=bulk, codomain=bulk), domain=composite, codomain=composite)."
    )
    with pytest.raises(TypeError) as caught:
        _plain_scalar_end(full, owner=owner, end=end, ng=2)
    _require(str(caught.value) == expected, f"the lift refusal changed:\n  got      {caught.value}\n  expected {expected}")


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_full_field_predicate_callers.py::test_the_plain_scalar_admission_does_not_swallow_the_bulk_refusal")
@pytest.mark.parametrize("class_name", ["IsotropicScattering", "IsotropicN2N", "IsotropicFission"])
def test_the_energy_family_parses_its_ends_once(class_name: str, monkeypatch: pytest.MonkeyPatch) -> None:
    r"""E1 (R33, amending R31): an energy binding parses each end once, at its construction (the admission), and holds the parsed ends as ``_scalar_ends``, a pair of tensor spaces; the consumer reads them and does not parse the
    domain again. A spy on the module's ``_plain_scalar_end`` counts the calls with ``end="domain"`` over one construction and two reads of ``production_rate`` (``IsotropicFission``) or of the held ends (the two transfers):
    1 of 1 for each class. First red: ``c4e9e6c9c``, ``IsotropicFission`` reads 2 (the constructor and ``production_rate``), and the three classes have no ``_scalar_ends``. Mutation: ``production_rate`` calls ``_plain_scalar_end``
    again. Exact on any host: a count."""
    from orpheus.numerics.space import TensorSpace
    from orpheus.transport.operators import isotropic_transfer as it
    from tests.gates.transport._phase_space_cases import slab_mesh

    mesh = slab_mesh()
    seen: list[str] = []
    real = it._plain_scalar_end

    def spy(space, *, owner, end, ng):
        seen.append(end)
        return real(space, owner=owner, end=end, ng=ng)

    monkeypatch.setattr(it, "_plain_scalar_end", spy)
    op = getattr(it, class_name).from_material_xs(mesh.mat_xs, space=mesh.bulk_space)
    if class_name == "IsotropicFission":
        op.production_rate
        op.production_rate
    ends = op._scalar_ends
    _require(len(ends) == 2 and all(isinstance(e, TensorSpace) for e in ends), f"_scalar_ends is not a pair of tensor spaces: {ends!r}")
    _require(ends[0] == mesh.bulk_space and ends[1] == mesh.bulk_space, "the held ends are not the bound ends")
    _require(seen.count("domain") == 1 and seen.count("codomain") == 1, f"the ends were parsed {seen.count('domain')} (domain) and {seen.count('codomain')} (codomain) times; once each expected ({seen})")
