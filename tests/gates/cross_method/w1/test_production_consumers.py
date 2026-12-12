r"""G11c (N11a, spec 7.12; rulings R20, R23, R31, R32, R33, R45): the consumers read the completion, or their own typing.

``Field.l2`` is the norm of the completion on the stored coordinates, spelled once as ``V.euclidean_norm(member)`` (a verb of the base ``FunctionSpace``, ``E.norm(E.member(self.coordinates_of(x)))`` with ``E = self.euclidean()``) and inherited by both arms;
the two diffusion norms call it; the reaction rate's covector is the integral pulled back through the multiplier of the cross section, one private method ``_pullback`` called twice, which calls the one primitive ``integral_pullback_covector`` of ``numerics/operator.py``; the completion ``E = V.euclidean()`` reads the seven readers
of ``V`` (the law of the readers).

Fixtures (``_n11_fixtures``): ``AngularFlux`` on the SN bulk, ``HarmonicMomentFlux`` on ``sn.moment_space(1)`` and the 0-D ``ScalarFlux`` (5 seeded POSITIVE draws each); a diffusion ``FullField`` on ``dm.full_field_space``; the cross-section fields
``CrossSectionField.fission_production_of(mat_xs)`` of the SN and diffusion slabs and ``hp.fission_production_field`` with positive random values. Hand weights: the quadrature weights and cell volumes of the fixture, the Legendre moment weight
``(2 l + 1) / 2`` (the orthogonality ``int P_l^2 dmu = 2 / (2 l + 1)``, ``[R]`` a statement of the moment layout, not read from a space), one on the counting energy slot; a sum of ``n`` positive terms is compared on its SQUARE within ``2 (n + k) eps``.

Rows: (i) ``l2 ** 2`` is the hand sum (green today), ``E.norm(member)`` without the door raises "is not a member of" (green today), and ``member.l2`` is bytewise ``V.euclidean_norm(member)`` and ``V.euclidean().norm(V.coordinates_of(member))``;
(ii) ``V.euclidean() is V.euclidean()`` on a tensor space and a full-field sum; (iii) the diffusion ``FullField`` norm is the hand sum over the 3 leaves, ``solve_diffusion_fixed_source`` has 0 calls of ``space.norm`` and 2 of ``.euclidean_norm(``,
``euclidean_norm`` is defined once, on the base (positive control: a second definition on ``TensorSpace`` of a copy reads red); (iv) the rate equals ``sum_g sum_x Sigma V phi`` within ``2 (n + 1) eps``, with ``adjoint=`` the weighted sum, the covector is bytewise ``Sigma.values * V.integral.values``,
a flux of another space of the same shape is refused, ``ast`` over ``integrated_reaction_rate.py`` reads 0 ``.flat(``, 0 ``DualPairing``, 0 ``integral``, 0 ``Covector(``, 1 ``MultiplicationOperator`` and 1 call of ``integral_pullback_covector``, both in ``_pullback``, itself called twice, and ``ast`` over ``operator.py`` reads one body of the primitive (one raw mint, one ``.integral``, one ``#783`` comment), which ``oriented_current_covector`` calls and nothing else (positive controls: planted ``.flat(``, construction, ``.integral``, ``Covector(`` and a second body read red);
(v) ``Field`` defines no ``inner_product`` (control: ``l2`` is found, and a planted definition is read); (vi) L17: on the three bulk spaces ``E`` and ``V`` agree bytewise on ``flat_on``, ``sharp_on``, ``apply_metric``, ``apply_inverse_metric``, on the cells of ``riesz(on=formed)`` and ``dual(on=formed)``,
differ only on the formless slots (``NoForm`` becomes the counting form and the variance becomes the four-valued ``Variance`` with the kind kept), and the seven readers agree (21 of 21; the control ``V.counting().metric_diagonal`` differs on 2 of 3).

Reading at the base tip ``ce3dbc998``: red: (i) the two structure legs by ``AttributeError`` (``euclidean_norm`` is absent), (ii) by value (``is`` is False on the tensor space) and by ``AttributeError`` on the sum, (iii) the norm row by ``AttributeError`` and its ``ast`` by value
(2 calls of ``space.norm``), (iv) the ``ast`` by value (2 ``.flat(`` calls), (v) by value (``inner_product`` is defined). Green (witnesses of bit-preserving re-points): the value clauses of (i), (iv) and (vi), the refusal of ``E.norm(member)``.


Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 26 rows, 10 red (5 by AttributeError (euclidean_norm, euclidean) and 5 by AssertionError (is-cached on the tensor space, the solver ast, the base-definition ast, the pullback ast, Field.inner_product)), 16 green (the witnesses listed above)."""

from __future__ import annotations

import ast
import re
import warnings

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _n11_fixtures as fx
from tests.gates.numerics.w1 import _source_probe as sp

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/numerics/w1/test_one_spelling_of_the_contraction.py")]


def _flux(which: str):
    from orpheus.transport.fields.angular_flux import AngularFlux
    from orpheus.transport.fields.harmonic_moment_flux import HarmonicMomentFlux
    from orpheus.transport.fields.scalar_flux import ScalarFlux

    if which == "angular":
        V = fx.space("sn.bulk")
        return V, lambda a: AngularFlux(values=a, space=V), fx.hand("sn.bulk")[0].reshape(V.shape), 2
    if which == "moment":
        p = fx.sn()
        V = p.moment_space(1)
        wl = np.array([(2 * l + 1) / 2 for l in range(V.shape[0])])
        hand = wl[:, None, None] * np.ones((1, p.ng, 1)) * np.asarray(p.volumes)[None, None, :]
        return V, lambda a: HarmonicMomentFlux(values=a, space=V, L=1, spatial_moments=1), hand, 2
    V = fx.space("hp")
    return V, lambda a: ScalarFlux(values=a, space=V), fx.hand("hp")[0].reshape(V.shape), 1


WHICH = ("angular", "moment", "scalar")


@pytest.mark.parametrize("which", WHICH)
def test_l2_squared_is_the_hand_sum(which: str) -> None:
    V, mint, w, k = _flux(which)
    n = int(np.prod(V.shape))
    for x in fx.draws(V):
        m = mint(x)
        want = float(np.sum(w * x * x))
        got = float(m.l2) ** 2
        assert abs(got - want) <= 2 * (n + k) * fx.EPS * want, f"{which}: l2**2 is {got!r}, the hand sum {want!r}"


@pytest.mark.parametrize("which", WHICH)
def test_the_completion_refuses_a_member_without_the_door(which: str) -> None:
    V, mint, _, _ = _flux(which)
    m = mint(fx.draws(V, 1)[0])
    with pytest.raises(ValueError, match=re.escape("is not a member of")):
        V.euclidean().norm(m)


@pytest.mark.verifies("spaces-completion-norm")
@pytest.mark.parametrize("which", WHICH)
def test_l2_is_the_one_spelling_of_the_completions_norm(which: str) -> None:
    V, mint, _, _ = _flux(which)
    for x in fx.draws(V):
        m = mint(x)
        a = np.array(float(m.l2)).tobytes()
        assert np.array(float(V.euclidean_norm(m))).tobytes() == a, f"{which}: member.l2 is not V.euclidean_norm(member)"
        assert np.array(float(V.euclidean().norm(V.coordinates_of(m)))).tobytes() == a, f"{which}: member.l2 is not E.norm(coordinates_of(member))"


@pytest.mark.verifies("spaces-completion-norm")
@pytest.mark.parametrize("name", ["sn.bulk", "sn.full"])
def test_the_completion_is_cached_on_both_arms(name: str) -> None:
    V = fx.space(name)
    assert V.euclidean() is V.euclidean(), f"{name}: euclidean() is not cached"


def _diffusion_member():
    from orpheus.transport.fields.scalar_boundary_flux import ScalarBoundaryFlux
    from orpheus.transport.fields.scalar_flux import ScalarFlux
    from orpheus.transport.full_field import FullField

    fs = fx.space("dm.full")
    tmpl = FullField.zeros(interior=ScalarFlux, boundary=ScalarBoundaryFlux, space=fs)
    rng = np.random.default_rng(7)
    flat = 0.5 + rng.random(fs.n_coordinates)
    return fs, FullField.from_flat(flat, tmpl), flat


@pytest.mark.verifies("spaces-completion-norm")
def test_the_full_field_norm_is_the_hand_sum_over_the_three_leaves() -> None:
    fs, member, flat = _diffusion_member()
    w, k = fx.hand("dm.full")
    want = float(np.sum(w * flat * flat))
    got = float(fs.euclidean_norm(member)) ** 2
    assert abs(got - want) <= 2 * (flat.size + int(k.max())) * fx.EPS * want, f"the FullField norm squared is {got!r}, the hand sum over the leaves {want!r}"


def _solver_counts(text: str, name: str = "solve_diffusion_fixed_source") -> tuple[int, int]:
    tree = sp.parse(text)
    fn = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == name]
    assert len(fn) == 1, f"{name} is not defined once"
    norm_on_space = [c for c in sp.calls_of(fn[0], "norm") if isinstance(c.func.value, ast.Name) and c.func.value.id == "space"]
    return len(norm_on_space), len(sp.calls_of(fn[0], "euclidean_norm"))


def test_the_diffusion_solver_calls_the_one_verb() -> None:
    text = sp.read("diffusion/solver.py")
    planted = sp.with_function_appended(text, "def _x(space, y):\n    return space.norm(y)\n\n\ndef _y(space, y):\n    return space.euclidean_norm(y)")
    assert (_solver_counts(planted, "_x"), _solver_counts(planted, "_y")) == ((1, 0), (0, 1)), "control: a planted space.norm( and a planted .euclidean_norm( are not counted"
    n_space, n_verb = _solver_counts(text)
    assert (n_space, n_verb) == (0, 2), f"solve_diffusion_fixed_source: {n_space} calls of space.norm, {n_verb} of .euclidean_norm(; expected 0 and 2"


def _defining_classes(text: str, name: str) -> list[str]:
    tree = sp.parse(text)
    return [c.name for c in ast.walk(tree) if isinstance(c, ast.ClassDef) and sp.defines(c, name)]


def test_euclidean_norm_is_defined_once_on_the_base() -> None:
    space_text = sp.read("numerics/space.py")
    planted = sp.with_function_appended(space_text, "class _Planted(TensorSpace):\n    def euclidean_norm(self, x):\n        return 0.0")
    assert len(_defining_classes(planted, "euclidean_norm")) == len(_defining_classes(space_text, "euclidean_norm")) + 1, "control: a planted second definition is not counted"
    assert _defining_classes(space_text, "euclidean_norm") == ["FunctionSpace"], f"euclidean_norm is defined in {_defining_classes(space_text, 'euclidean_norm')}"
    assert _defining_classes(sp.read("numerics/direct_sum.py"), "euclidean_norm") == [], "the sum arm defines euclidean_norm"


def _rate_inputs():
    from orpheus.transport.fields.cross_section_field import CrossSectionField

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sigma = {"sn": CrossSectionField.fission_production_of(fx.sn().mat_xs), "dm": CrossSectionField.fission_production_of(fx.dm().mat_xs), "hp": fx.hp().fission_production_field}
    vol = {"sn": np.asarray(fx.sn().volumes), "dm": np.asarray(fx.dm().volumes), "hp": np.ones(1)}
    return sigma, vol


def _positive(shape, seed):
    return 0.5 + np.random.default_rng(seed).random(shape)


@pytest.mark.verifies("spaces-completion-norm")
@pytest.mark.parametrize("method", ["sn", "dm", "hp"])
def test_the_rate_is_the_volume_integrated_reaction_density(method: str) -> None:
    from orpheus.transport.fields.cross_section_field import CrossSectionField
    from orpheus.transport.fields.scalar_flux import ScalarFlux
    from orpheus.transport.integrated_reaction_rate import IntegratedReactionRate

    sigma0, vol = _rate_inputs()
    V = sigma0[method].space
    n = int(np.prod(V.shape))
    for seed in range(5):
        s = CrossSectionField(values=_positive(V.shape, 100 + seed), space=V)
        phi = ScalarFlux(values=_positive(V.shape, 200 + seed), space=V)
        dag = ScalarFlux(values=_positive(V.shape, 300 + seed), space=V)
        rate = IntegratedReactionRate(s)
        want = float(np.sum(s.values * vol[method][None, :] * phi.values))
        assert abs(rate.evaluate(phi) - want) <= 2 * (n + 1) * fx.EPS * want, f"{method}: the rate is not sum_g sum_x Sigma V phi"
        want_adj = float(np.sum(dag.values * s.values * vol[method][None, :] * phi.values))
        assert abs(rate.evaluate(phi, adjoint=dag) - want_adj) <= 2 * (n + 1) * fx.EPS * want_adj, f"{method}: the adjoint-weighted rate is not sum phi_dagger Sigma V phi"
        assert np.asarray(rate.covector.values).tobytes() == np.asarray(s.values * V.integral.values).tobytes(), f"{method}: the covector is not Sigma * integral (one elementwise product)"


@pytest.mark.parametrize("method", ["sn", "dm", "hp"])
def test_a_flux_of_another_space_of_the_same_shape_is_refused(method: str) -> None:
    from orpheus.transport.fields.scalar_flux import ScalarFlux
    from orpheus.transport.integrated_reaction_rate import IntegratedReactionRate

    sigma, _ = _rate_inputs()
    V = sigma[method].space
    if method == "hp":
        from tests.gates.numerics.w1 import _pair_probe as pp

        W = pp.tensor(pp.M, (pp.energy_axis(V.shape[0]), pp.diag_axis("spatial", (2.5,))))
    else:
        W = V.counting()
    assert V.shape == W.shape and V != W, "the fixture: the counting completion is a space of one shape that is not V (the spatial weights are not 1)"
    with pytest.raises(ValueError, match=re.escape("is not a member of")):
        IntegratedReactionRate(sigma[method]).evaluate(ScalarFlux(values=_positive(W.shape, 1), space=W))


def _rate_counts(text: str) -> dict[str, object]:
    tree = sp.parse(text)
    fns = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == "_pullback"]
    inside = {id(c) for f in fns for c in ast.walk(f)}
    mult = [c for c in ast.walk(tree) if isinstance(c, ast.Call) and sp.called_names(ast.Module(body=[ast.Expr(c)], type_ignores=[]))[:1] == ["MultiplicationOperator"]]
    prim = sp.calls_of(tree, "integral_pullback_covector") or [c for c in ast.walk(tree) if isinstance(c, ast.Call) and getattr(c.func, "id", None) == "integral_pullback_covector"]
    integral = [a for a in ast.walk(tree) if isinstance(a, ast.Attribute) and a.attr == "integral"]
    mints = [c for c in ast.walk(tree) if isinstance(c, ast.Call) and getattr(c.func, "id", getattr(c.func, "attr", None)) == "Covector"]
    return {
        "flat": len(sp.calls_of(tree, "flat")),
        "dual_pairing": sum(1 for c in ast.walk(tree) if isinstance(c, ast.Call) and getattr(c.func, "id", getattr(c.func, "attr", None)) == "DualPairing"),
        "mult": len(mult),
        "mult_inside": sum(id(c) in inside for c in mult),
        "integral": len(integral),
        "covector_mints": len(mints),
        "primitive_calls": len(prim),
        "primitive_inside": sum(id(c) in inside for c in prim),
        "pullback_defs": len(fns),
        "pullback_calls": len(sp.calls_of(tree, "_pullback")),
    }


def test_the_rate_module_spells_the_pullback_once() -> None:
    """The rate module builds the multiplier and calls the one primitive of the pullback; it reads no integral and mints no covector itself."""
    text = sp.read("transport/integrated_reaction_rate.py")
    real = _rate_counts(text)
    ctrl = _rate_counts(sp.with_function_appended(text, "def _p(v, x):\n    MultiplicationOperator(v)\n    Covector(values=v, space=x)\n    return v.flat(x) + x.integral.values\n"))
    assert ctrl["flat"] == real["flat"] + 1 and ctrl["mult"] == real["mult"] + 1 and ctrl["integral"] == real["integral"] + 1 and ctrl["covector_mints"] == real["covector_mints"] + 1, (
        "control: a planted .flat(, construction, .integral and Covector( are not counted"
    )
    want = {"flat": 0, "dual_pairing": 0, "mult": 1, "mult_inside": 1, "integral": 0, "covector_mints": 0, "primitive_calls": 1, "primitive_inside": 1, "pullback_defs": 1, "pullback_calls": 2}
    assert real == want, f"integrated_reaction_rate.py reads {real}, expected {want}"


def _prim_counts(text: str, name: str) -> dict[str, int]:
    tree = sp.parse(text)
    defs = [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == name]
    inside = {id(c) for f in defs for c in ast.walk(f)}
    mints = [c for c in ast.walk(tree) if isinstance(c, ast.Call) and getattr(c.func, "id", None) == "Covector"]
    integral = [a for a in ast.walk(tree) if isinstance(a, ast.Attribute) and a.attr == "integral"]
    return {
        "defs": len(defs),
        "mints_inside": sum(id(c) in inside for c in mints),
        "integral_inside": sum(id(a) in inside for a in integral),
        "calls_of_primitive_inside": sum(id(c) in inside and getattr(c.func, "id", None) == "pullback_covector" for c in ast.walk(tree) if isinstance(c, ast.Call)),
        "comment_783": sum(line.lstrip().startswith("#") and "#783" in line for line in text.splitlines()),
        "debt_tag_783": sum("ELEGANCE-DEBT[" in line and "#783" in line for line in text.splitlines()),
    }


def test_the_pullback_of_the_integral_has_one_body_and_one_783_comment() -> None:
    """The pullback of a covector through a bound operator is ONE body, ``pullback_covector`` (the one raw ``Covector`` mint and the one #783 comment); the integral's pullback is its specialisation (no mint, the one ``.integral`` read, a call of the primitive); the oriented current is a call of the specialisation."""
    module = sp.read("numerics/operator.py")
    primitive, special = (_prim_counts(module, n) for n in ("pullback_covector", "integral_pullback_covector"))
    for name in ("pullback_covector", "integral_pullback_covector"):
        ctrl = _prim_counts(sp.with_function_appended(module, f"def {name}(op):\n    # #783\n    return Covector(values=op.codomain.integral.values, space=op)\n"), name)
        real = _prim_counts(module, name)
        assert all(ctrl[k] == real[k] + 1 for k in ("defs", "mints_inside", "integral_inside", "comment_783")), f"control: a planted second body of {name}, its raw mint, its .integral read and its #783 comment are counted"
    assert primitive["defs"] == 1 and primitive["mints_inside"] == 1 and primitive["integral_inside"] == 0 and primitive["comment_783"] == 1 and primitive["debt_tag_783"] == 1, f"operator.py: pullback_covector reads {primitive}"
    assert special["defs"] == 1 and special["mints_inside"] == 0 and special["integral_inside"] == 1 and special["calls_of_primitive_inside"] == 1, f"operator.py: integral_pullback_covector reads {special}"
    trace = sp.parse(sp.read("numerics/trace.py"))
    current = [n for n in ast.walk(trace) if isinstance(n, ast.FunctionDef) and n.name == "oriented_current_covector"]
    assert len(current) == 1
    body = ast.Module(body=current[0].body, type_ignores=[])
    assert sp.called_names(body) == ["integral_pullback_covector"], f"oriented_current_covector calls {sp.called_names(body)}"
    assert "#783" not in sp.read("numerics/trace.py") and sp.read("transport/integrated_reaction_rate.py").count("#783") == 0, "a second #783 comment stands beside the primitive's"


def _has_inner_product(text: str) -> bool:
    return sp.defines(sp.klass(sp.parse(text), "Field"), "inner_product")


def test_field_has_no_inner_product() -> None:
    text = sp.read("numerics/field.py")
    cls = sp.klass(sp.parse(text), "Field")
    assert sp.defines(cls, "l2"), "control: the predicate does not find l2 on Field"
    tree = sp.parse(text)
    sp.klass(tree, "Field").body.append(ast.parse("def inner_product(self, other):\n    return 0.0").body[0])
    assert sp.defines(sp.klass(tree, "Field"), "inner_product"), "control: a planted inner_product is not found"
    assert not _has_inner_product(text), "Field defines inner_product"


def _formed_cells(V, which: str, formed):
    W = getattr(V, which)(on=frozenset(formed))
    return {l: (W.factor(l).kind, W.factor(l).chart) for l in V.labels}


@pytest.mark.verifies("spaces-formless-refusal")
@pytest.mark.parametrize("name", fx.BULK_NAMES)
def test_the_completion_reads_the_forms_of_V(name: str) -> None:
    from orpheus.numerics.factor import FormlessVariance, Variance
    from orpheus.numerics.metric import NoForm

    V = fx.space(name)
    E = V.euclidean()
    formed = V.formed_labels
    for x in fx.draws(V):
        for verb in ("apply_metric", "apply_inverse_metric"):
            assert np.asarray(getattr(E, verb)(x)).tobytes() == np.asarray(getattr(V, verb)(x)).tobytes(), f"{name}: E.{verb} differs from V's"
        assert np.asarray(E.flat_on(x, formed)).tobytes() == np.asarray(V.flat_on(x, formed)).tobytes(), f"{name}: flat_on(formed)"
        assert np.asarray(E.sharp_on(x, formed)).tobytes() == np.asarray(V.sharp_on(x, formed)).tobytes(), f"{name}: sharp_on(formed)"
    assert _formed_cells(E, "riesz", formed) == _formed_cells(V, "riesz", formed), f"{name}: the cells of riesz(on=formed)"
    assert _formed_cells(E, "dual", formed) == _formed_cells(V, "dual", formed), f"{name}: the cells of dual(on=formed)"
    for lab in V.labels:
        f, g = V.factor(lab), E.factor(lab)
        if lab in formed:
            assert f == g, f"{name} {lab}: a formed slot changed in the completion"
        else:
            assert isinstance(f.axis.form, NoForm) and not isinstance(g.axis.form, NoForm), f"{name} {lab}: NoForm did not become the counting form"
            assert isinstance(f.variance, FormlessVariance) and isinstance(g.variance, Variance), f"{name} {lab}: the variance did not become the four-valued Variance"
            assert (g.kind, g.chart) == (f.kind, f.chart), f"{name} {lab}: the kind and the chart implied by the formless variance were not kept"


def _readings(V):
    return {
        "apply_metric": lambda x: np.asarray(V.apply_metric(x)).tobytes(),
        "apply_inverse_metric": lambda x: np.asarray(V.apply_inverse_metric(x)).tobytes(),
        "metric_diagonal": lambda x: np.asarray(V.metric_diagonal()).tobytes(),
        "rank": lambda x: repr(V.rank),
        "positive": lambda x: repr(V.positive),
        "negative": lambda x: repr(V.negative),
        "kernel_basis": lambda x: np.asarray(V.kernel_basis()).tobytes(),
    }


@pytest.mark.verifies("spaces-formless-refusal")
def test_the_seven_readers_of_V_are_those_of_its_completion() -> None:
    n = 0
    differs = 0
    for name in fx.BULK_NAMES:
        V = fx.space(name)
        x = fx.draws(V, 1)[0]
        rv, re_ = _readings(V), _readings(V.euclidean())
        for key in rv:
            assert rv[key](x) == re_[key](x), f"{name}: the reader {key} of V is not that of V.euclidean()"
            n += 1
        differs += rv["metric_diagonal"](x) != _readings(V.counting())["metric_diagonal"](x)
    assert n == 21, f"{n} readings, expected 21"
    assert differs == 2, f"the control V.counting().metric_diagonal differs on {differs} of 3 spaces, expected 2"
