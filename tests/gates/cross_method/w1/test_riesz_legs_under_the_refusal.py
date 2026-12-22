r"""G11b (N11a, spec 7.12; rulings R8, R30, R35, R37): the Riesz legs are not edited, and keep acting on a space with a formless slot once the refusal is in force.

After this unit a tensor space's ``apply_metric`` is ``flat_on(x, formed_labels)`` and ``apply_inverse_metric`` is ``sharp_on(x, formed_labels)``; ``RieszLowerOperator`` and ``RieszRaiseOperator`` keep calling ``apply_metric`` (the lower leg on the space,
the raise leg on its dual). A sum's ``apply_metric`` keeps today's body (``_act`` over each summand's verb, with its typed door).

Fixtures (``_n11_fixtures``): the 6 spaces SN bulk, one SN trace leaf (``xmin``), diffusion bulk, the 0-D space, ``sn.full_field_space`` and ``dm.full_field_space``; 5 seeded POSITIVE arrays each; the hand diagonal of every space is written from
the fixture's own quadrature weights, cell volumes, face cosine form and area. ``FissionOperator`` of ``slab_dd_p1`` (``cc.atoms(problem)["FissionOperator"]``, an operator on the flux sum) for (iii); ``HomogeneousProblem(get_mixture("A", "2g")).isotropic_scattering``
(an energy-mixing operator on the 0-D space) for (vi).

Rows: (i) lower leg equals the hand product of the formed factors' diagonals within ``2 k eps`` and the raise leg the hand masked reciprocal product within the same bound; (ii) a tensor space's ``apply_metric`` is bytewise ``flat_on(x, formed_labels)``
and ``apply_inverse_metric`` bytewise ``sharp_on(x, formed_labels)``, and by ``ast`` the tensor bodies read ``formed_labels`` while the sum's call ``_act`` and name none of ``flat_on``, ``sharp_on``, ``formed_labels`` (positive control: ``formed_labels``
appended to a copy of the sum's body reads red; the tensor bodies are found reading it); (iii) ``.H`` of the fission operator acts and returns a typed ``FullField`` with the ends exchanged; (iv) ``ast``: the legs call ``apply_metric`` and name neither
``flat_on`` nor ``sharp_on``; (v) each leg is constructed once in ``orpheus/``, inside ``AdjointOperator`` (positive control: both class definitions found; a call appended in another class of a copy of ``operator.py`` reads 3 and red);
(vi) ``op.H.apply(y)`` equals ``(A.T @ (g_cod * y)) / g_dom`` within ``2 (n + k) eps`` times ``(|A.T| @ |g_cod * y|) / g_dom`` on 5 seeded ``y``, with ``A`` dense from the unit vectors and not symmetric.
Mutation aim (2) of 7.12: the discriminating rows of (i) are the SN and diffusion bulks, whose spatial weights differ from 1, and the 0-D row cannot read it (its spatial weight is 1); the gate asserts both facts.

Reading at the base tip ``ce3dbc998``: (ii) red by value for the tensor ``ast`` (the bodies pass ``self.labels``, not ``formed_labels``); everything else green (witnesses of a bit-preserving re-spelling and of laws of unchanged legs): (i), (ii) bytes,
(ii) sum ``ast``, (iii), (iv), (v), (vi).


Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 17 rows, 1 red (1 by AssertionError (the tensor bodies do not read formed_labels)), 16 green (the witnesses listed above). Green rows 7.12 does not name (findings, each a bit-preserving fact): the 4 byte rows of (ii), the clause (iv) ``ast`` and the fact row of the discriminating spatial weights."""

from __future__ import annotations

import ast
import warnings

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _n11_fixtures as fx
from tests.gates.numerics.w1 import _source_probe as sp

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/numerics/w1/test_riesz_leg_is_the_spaces_verb.py")]

SIX = ("sn.bulk", "sn.trace", "dm.bulk", "hp", "sn.full", "dm.full")
TENSORS = ("sn.bulk", "sn.trace", "dm.bulk", "hp")


@pytest.mark.verifies("spaces-formless-refusal")
@pytest.mark.parametrize("name", SIX)
def test_the_legs_are_the_hand_products(name: str) -> None:
    from orpheus.numerics.operator import RieszLowerOperator, RieszRaiseOperator

    V = fx.space(name)
    diag, k = fx.hand(name)
    for x in fx.draws(V):
        ok, worst = fx.within(RieszLowerOperator(V).apply(x), diag * np.asarray(x).reshape(-1), 2 * k * fx.EPS)
        assert ok, f"{name}: the lower leg is beyond 2 k eps of the hand product (worst ratio {worst:.3g})"
        recip = np.where(diag != 0, 1.0 / np.where(diag != 0, diag, 1.0), 0.0)
        ok, worst = fx.within(RieszRaiseOperator(V).apply(x), recip * np.asarray(x).reshape(-1), 2 * k * fx.EPS)
        assert ok, f"{name}: the raise leg is beyond 2 k eps of the hand masked reciprocal product (worst ratio {worst:.3g})"


def test_the_discriminating_rows_are_the_sn_and_diffusion_ones() -> None:
    """Mutation (2) of 7.12 (a missing last formed label) moves a row only where the spatial weight differs from 1: the SN and diffusion bulks, not the 0-D space. The weights are read from the fixtures (the cell volumes; the 0-D space's own diagonal)."""
    assert bool(np.any(np.asarray(fx.sn().volumes) != 1.0)), "the SN spatial weights are all 1"
    assert bool(np.any(np.asarray(fx.dm().volumes) != 1.0)), "the diffusion spatial weights are all 1"
    assert bool(np.all(np.asarray(fx.space("hp").metric_diagonal()) == 1.0)), "the 0-D weights are not all 1"


@pytest.mark.verifies("spaces-formless-refusal")
@pytest.mark.parametrize("name", TENSORS)
def test_a_tensor_spaces_metric_is_flat_on_the_formed_labels(name: str) -> None:
    V = fx.space(name)
    for x in fx.draws(V):
        assert np.asarray(V.apply_metric(x)).tobytes() == np.asarray(V.flat_on(x, V.formed_labels)).tobytes(), f"{name}: apply_metric is not flat_on(x, formed_labels)"
        assert np.asarray(V.apply_inverse_metric(x)).tobytes() == np.asarray(V.sharp_on(x, V.formed_labels)).tobytes(), f"{name}: apply_inverse_metric is not sharp_on(x, formed_labels)"


def _bodies(text: str, cls: str):
    c = sp.klass(sp.parse(text), cls)
    return [sp.method(c, "apply_metric"), sp.method(c, "apply_inverse_metric")]


def test_the_tensor_bodies_read_the_formed_labels() -> None:
    for fn in _bodies(sp.read("numerics/space.py"), "TensorSpace"):
        assert "formed_labels" in sp.names_in(fn), f"TensorSpace.{fn.name} does not read formed_labels"


def _sum_ok(text: str) -> list[str]:
    bad = []
    for fn in _bodies(text, "DirectSumSpace"):
        names = sp.names_in(fn)
        if "_act" not in names:
            bad.append(f"{fn.name} does not call _act")
        bad += [f"{fn.name} names {n}" for n in ("flat_on", "sharp_on", "formed_labels") if n in names]
    return bad


def test_the_sums_bodies_are_the_summandwise_ones() -> None:
    text = sp.read("numerics/direct_sum.py")
    planted = sp.with_statement_appended_to_method(text, "DirectSumSpace", "apply_metric", "_ = self.formed_labels")
    assert _sum_ok(planted), "control: formed_labels appended to the sum's apply_metric does not read red"
    assert _sum_ok(text) == [], f"the sum's bodies: {_sum_ok(text)}"


def test_the_typed_door_of_the_flux_sum_adjoint() -> None:
    from orpheus.transport.full_field import FullField
    from tests.gates.cross_method import _source_chart_cases as cc

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        op = cc.atoms(cc.problems()["slab_dd_p1"]())["FissionOperator"]
    adj = op.H
    assert adj.codomain == op.domain and adj.domain == op.codomain, "the adjoint's ends are not the exchanged ends"
    y = np.random.default_rng(0).standard_normal(adj.domain.n_coordinates)
    out = adj.apply(adj.domain.member(y))
    assert isinstance(out, FullField), f"the adjoint returned a {type(out).__name__}, not a typed FullField"


def test_the_legs_act_through_the_pair_and_the_whole_arm_calls_apply_metric() -> None:
    tree = sp.parse(sp.read("numerics/operator.py"))
    # RE-POSED by W2a A3: a leg acts through its identification's ``lower`` / ``raise_``; the WHOLE arm's two verbs call ``apply_metric``; neither layer names ``flat_on`` or ``sharp_on``.
    for cls, verb in (("RieszLowerOperator", "lower"), ("RieszRaiseOperator", "raise_")):
        c = sp.klass(tree, cls)
        for fn in (sp.method(c, m) for m in ("apply", "apply_transpose")):
            assert verb in sp.called_names(fn), f"{cls}.{fn.name} does not call the identification's {verb}"
            assert not ({"flat_on", "sharp_on", "apply_metric"} & sp.names_in(fn)), f"{cls}.{fn.name} acts on the space directly"
    identification = sp.parse(sp.read("numerics/identification.py"))
    fn = sp.method(sp.klass(identification, "WholeIdentification"), "lower")
    assert "apply_metric" in sp.called_names(fn), "WholeIdentification.lower does not call apply_metric"
    assert not ({"flat_on", "sharp_on"} & sp.names_in(fn)), "WholeIdentification.lower names flat_on or sharp_on"
    # one raising body (SQ69.1): the lowering action of the partner, on the base, which no arm overrides
    body = sp.method(sp.klass(identification, "Identification"), "raise_")
    assert {"lower", "partner"} <= set(sp.called_names(body)), "Identification.raise_ does not lower at the partner"


_LEGS = ("RieszLowerOperator", "RieszRaiseOperator")


def _constructions(texts: dict[str, str]) -> list[tuple[str, str, str | None]]:
    out = []
    for name, text in texts.items():
        def walk(node, cls):
            for child in ast.iter_child_nodes(node):
                k = child.name if isinstance(child, ast.ClassDef) else cls
                if isinstance(child, ast.Call):
                    f = child.func
                    nm = f.attr if isinstance(f, ast.Attribute) else getattr(f, "id", None)
                    if nm in _LEGS:
                        out.append((name, nm, cls))
                walk(child, k)

        walk(ast.parse(text), None)
    return out


@pytest.mark.verifies("spaces-adjoint-formless-slot")
def test_each_leg_is_constructed_by_the_adjoint_and_by_its_opposite() -> None:
    root = sp.ORPHEUS
    texts = {str(p.relative_to(root)): p.read_text() for p in sorted(root.rglob("*.py"))}
    op = "numerics/operator.py"
    defs = [n.name for n in ast.walk(ast.parse(texts[op])) if isinstance(n, ast.ClassDef) and n.name in _LEGS]
    assert sorted(defs) == sorted(_LEGS), "control: the census does not find both class definitions"
    real = _constructions(texts)
    planted = {op: sp.with_function_appended(texts[op], "class _Planted:\n    def f(self, v):\n        return RieszLowerOperator(v)")}
    assert len(_constructions(planted)) == len(_constructions({op: texts[op]})) + 1, "control: a call appended in another class is not counted"
    lower, raise_ = _LEGS
    assert sorted((n, c) for _, n, c in real) == sorted([(lower, "AdjointOperator"), (raise_, "AdjointOperator"), (lower, raise_), (raise_, lower)]), f"the legs are constructed {[(n, c) for _, n, c in real]}"


@pytest.mark.verifies("spaces-adjoint-formless-slot")
def test_the_adjoint_along_energy_is_the_coordinate_transpose() -> None:
    p = fx.hp()
    op = p.isotropic_scattering
    V = op.domain
    n = int(V.n_coordinates)
    A = np.zeros((n, n))
    for j in range(n):
        e = np.zeros(n)
        e[j] = 1.0
        A[:, j] = np.asarray(op.apply(e.reshape(V.shape))).reshape(-1)
    assert not np.allclose(A, A.T), "the dense matrix is symmetric: the comparison cannot fail"
    g, kk = fx.hand("hp")
    k = int(kk.max())
    for y in fx.draws(op.codomain):
        got = np.asarray(op.H.apply(y)).reshape(-1)
        gy = g * y.reshape(-1)
        want = (A.T @ gy) / g
        scale = (np.abs(A.T) @ np.abs(gy)) / g
        assert np.all(np.abs(got - want) <= 2 * (n + k) * fx.EPS * scale), f"op.H.apply(y) is not (A.T @ (g y)) / g within 2 (n + k) eps, worst {np.max(np.abs(got - want) / scale):.3g}"
