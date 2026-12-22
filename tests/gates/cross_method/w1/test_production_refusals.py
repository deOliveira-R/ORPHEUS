r"""G11d (N11a, spec 7.12; rulings R19, R25, R32, R34, R38, R43): the energy window closes. ``flat_on(L)`` and ``sharp_on(L)`` refuse a formless label in ``L``; whole-space ``flat`` is ``flat_on(all labels)``; ``norm`` and ``inner_product``
refuse through the one body of the contraction; ``apply_metric``, ``apply_inverse_metric`` and the readers are permanent partial verbs; ``riesz``, ``flat_on`` and ``sharp_on`` share one predicate and one ``raise``, ``formed_labels_in(on, verb)``.

The message (R43): it begins with the name of the verb that holds the raise and ``is not defined: `` (``flat_on`` for ``flat``, ``norm``, ``inner_product`` and ``flat_on``; ``sharp_on`` for ``sharp_on``) and ends ``complete the formless slots with euclidean()``.

Fixtures (``_n11_fixtures``): the 7 production energy-bearing spaces ``sn.bulk``, ``sn.full``, ``sn.trace`` (``xmin``), ``dm.bulk``, ``dm.full``, ``dm.trace``, ``hp``; seeded positive arrays; for (v) a hand tensor space of ``_pair_probe`` with a
signed diagonal form ``(1, -1, 2)`` on one formed slot and a formless energy slot (its ``negative`` is one negative direction times the 2 groups, 2).

Rows: (i) 35 cells (7 spaces x 5 verbs) each raise the refusal; (ii) ``flat_on(x, ["energy", "spatial"])`` raises as well (7 cells); (iii) the partial verbs do not refuse (the 7 + 5 = 12 readings of the 3 bulk spaces, 36 cells); (iv) the completion works
(``V.euclidean().norm`` and ``.inner_product`` are finite floats on all 7 spaces, the sums through the per-summand completion) and ``V.euclidean_norm(x)`` is bytewise ``V.euclidean().norm(V.coordinates_of(x))``; (v) the order of refusals on the hand
signed formless space (``norm`` says ``needs a positive form``, ``inner_product`` the formless fragments); (vi) ``ast``: ``TensorSpace.flat_on`` and ``sharp_on`` use ``formed_labels_in`` and ``_metric_on`` and ``_whole_metric`` hold no ``raise`` (control: a
``raise`` planted in ``_metric_on`` reads red); (vii) ``ast`` census of ``numerics/``: exactly one place composes a message holding ``is not defined: ``, ``formless_refusal``, whose value ``formed_labels_in`` raises, and ``riesz``, ``flat_on``, ``sharp_on`` call that parse (control: ``riesz``'s old raise
restored reads 2); (viii) ``riesz`` on a formless label has the head ``riesz is not defined: `` and the shared tail.

Reading at the base tip ``ce3dbc998``: (i) 0 of 35 raise: 33 cells ``DID NOT RAISE`` and the 2 cells ``sharp_on`` on the two sums by ``AttributeError`` (absent); (ii) 0 of 7 raise; (iii) green (a witness; the clause that discriminates the refused site);
(iv) the sums red by ``AttributeError`` (no ``euclidean``), the tensor completion green, ``euclidean_norm`` red by ``AttributeError``; (v) ``norm`` green (the positivity message), ``inner_product`` red (returns a float); (vi) red by value (``formed_labels_in`` is absent);
(vii) red by value (the one raise sits in ``riesz``); (viii) red on the tail.


Recorded run at the base tip (``python -O -m pytest``, the nine files together, ``scratch/ontology/w1/open/N11/gates/run_tip.log``): this file 66 rows, 57 red (41 by DID NOT RAISE, 11 by AttributeError (sharp_on on the two sums, euclidean, euclidean_norm), 5 by AssertionError (the tail of riesz x3, the placement ast, the census)), 9 green (the witnesses listed above). Green rows 7.12 does not name (findings): the completion of the 5 tensor spaces in (iv) and the ``norm`` half of (v)."""

from __future__ import annotations

import ast
import re

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _n11_fixtures as fx
from tests.gates.numerics.w1 import _source_probe as sp

pytestmark = [pytest.mark.foundation, pytest.mark.rests_on("tests/gates/numerics/w1/test_flat_in_slot_order.py")]

TAIL = "complete the formless slots with euclidean()"
HEAD = {"flat": "flat_on", "norm": "flat_on", "inner_product": "flat_on", "flat_on": "flat_on", "sharp_on": "sharp_on"}
VERBS = tuple(HEAD)


def _call(V, verb: str, x, y):
    if verb == "flat":
        return V.flat(x)
    if verb == "norm":
        return V.norm(x)
    if verb == "inner_product":
        return V.inner_product(x, y)
    if verb == "flat_on":
        return V.flat_on(x, ["energy"])
    return V.sharp_on(x, ["energy"])


def _refused(exc: ValueError, head: str) -> None:
    text = str(exc)
    assert text.startswith(f"{head} is not defined: "), f"the message begins {text[:60]!r}, expected {head!r} then 'is not defined: '"
    assert text.endswith(TAIL), f"the message ends {text[-70:]!r}, expected {TAIL!r}"


@pytest.mark.verifies("spaces-formless-refusal")
@pytest.mark.parametrize("verb", VERBS)
@pytest.mark.parametrize("name", fx.SPACE_NAMES)
def test_the_formless_window_is_refused(name: str, verb: str) -> None:
    V = fx.space(name)
    x, y = fx.draws(V, 2)
    with pytest.raises(ValueError) as caught:
        _call(V, verb, x, y)
    _refused(caught.value, HEAD[verb])


@pytest.mark.verifies("spaces-formless-refusal")
@pytest.mark.parametrize("name", fx.SPACE_NAMES)
def test_any_selected_formless_label_refuses(name: str) -> None:
    V = fx.space(name)
    x = fx.draws(V, 1)[0]
    with pytest.raises(ValueError) as caught:
        V.flat_on(x, ["energy", "spatial"])
    _refused(caught.value, "flat_on")


@pytest.mark.verifies("spaces-formless-refusal")
@pytest.mark.parametrize("name", fx.BULK_NAMES)
def test_the_partial_verbs_do_not_refuse(name: str) -> None:
    V = fx.space(name)
    x = fx.draws(V, 1)[0]
    formed = V.formed_labels
    readings = {
        "apply_metric": lambda: V.apply_metric(x),
        "apply_inverse_metric": lambda: V.apply_inverse_metric(x),
        "flat_on(formed)": lambda: V.flat_on(x, formed),
        "sharp_on(formed)": lambda: V.sharp_on(x, formed),
        "riesz(on=formed)": lambda: V.riesz(on=frozenset(formed)),
        "dual()": lambda: V.dual(),
        "integral": lambda: V.integral,
        "negative": lambda: V.negative,
        "positive": lambda: V.positive,
        "metric_diagonal()": lambda: V.metric_diagonal(),
        "rank": lambda: V.rank,
        "kernel_basis()": lambda: V.kernel_basis(),
    }
    assert len(readings) == 12
    for key, read in readings.items():
        try:
            read()
        except ValueError as e:
            pytest.fail(f"{name}: {key} refuses: {e}")


@pytest.mark.verifies("spaces-completion-norm")
@pytest.mark.parametrize("name", fx.SPACE_NAMES)
def test_the_completion_works(name: str) -> None:
    V = fx.space(name)
    x, y = fx.draws(V, 2)
    E = V.euclidean()
    for what, val in (("norm", E.norm(x)), ("inner_product", E.inner_product(x, y))):
        assert isinstance(val, float) and np.isfinite(val), f"{name}: E.{what} is {val!r}"


@pytest.mark.verifies("spaces-completion-norm")
@pytest.mark.parametrize("name", fx.SPACE_NAMES)
def test_euclidean_norm_is_the_completions_norm_of_the_coordinates(name: str) -> None:
    V = fx.space(name)
    x = fx.draws(V, 1)[0]
    a = np.array(float(V.euclidean_norm(x))).tobytes()
    assert a == np.array(float(V.euclidean().norm(V.coordinates_of(x)))).tobytes(), f"{name}: euclidean_norm differs from euclidean().norm(coordinates_of(x))"


def _signed_formless():
    from orpheus.numerics.factor import Factor, FormlessVariance, Variance
    from orpheus.numerics.space import TensorSpace
    from tests.gates.numerics.w1 import _pair_probe as pp

    ax = pp.diag_axis("s", (1.0, -1.0, 2.0))
    return TensorSpace.of_axes(Factor(ax, Variance(pp.M, pp.D), pp.whole(ax)), Factor(pp.energy_axis(2), FormlessVariance.MEASURE, pp.whole(pp.energy_axis(2))))


def test_a_signed_formless_space_gives_the_positivity_message_to_norm() -> None:
    V = _signed_formless()
    assert V.negative > 0 and "energy" not in V.formed_labels, "the hand space: a signed form and a formless slot"
    with pytest.raises(ValueError, match=re.escape("needs a positive form")):
        V.norm(np.ones(V.shape))


@pytest.mark.verifies("spaces-formless-refusal")
def test_a_signed_formless_space_gives_the_formless_message_to_inner_product() -> None:
    V = _signed_formless()
    with pytest.raises(ValueError) as caught:
        V.inner_product(np.ones(V.shape), np.ones(V.shape))
    _refused(caught.value, "flat_on")


def _space_tree(text: str | None = None):
    return sp.parse(text if text is not None else sp.read("numerics/space.py"))


def _uses_parse(fn: ast.FunctionDef) -> bool:
    return "formed_labels_in" in sp.called_names(fn)


def _raises_in(fn: ast.FunctionDef) -> int:
    return sum(isinstance(n, ast.Raise) for n in ast.walk(fn))


def _vi_findings(text: str) -> list[str]:
    cls = sp.klass(_space_tree(text), "TensorSpace")
    bad = [f"TensorSpace.{n} does not call formed_labels_in" for n in ("flat_on", "sharp_on") if not _uses_parse(sp.method(cls, n))]
    bad += [f"TensorSpace.{n} holds a raise" for n in ("_metric_on", "_whole_metric") if _raises_in(sp.method(cls, n))]
    return bad


def test_the_refusal_lives_in_the_selection_and_not_in_the_metric() -> None:
    text = sp.read("numerics/space.py")
    planted = sp.with_statement_appended_to_method(text, "TensorSpace", "_metric_on", "raise ValueError('planted')")
    assert any("_metric_on holds a raise" in f for f in _vi_findings(planted)), "control: a raise planted in _metric_on is not read"
    assert _vi_findings(text) == [], f"the refusal's placement: {_vi_findings(text)}"


def _census(texts: dict[str, str]) -> list[tuple[str, str]]:
    """The ``(file, function)`` of every string literal holding ``is not defined: `` that is not a docstring: the places the refusal's message is COMPOSED."""
    out = []
    for name, text in texts.items():
        for fn in ast.walk(ast.parse(text)):
            if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                body = fn.body[1:] if fn.body and isinstance(fn.body[0], ast.Expr) and isinstance(fn.body[0].value, ast.Constant) else fn.body
                out += [(name, fn.name) for stmt in body for n in ast.walk(stmt) if isinstance(n, ast.Constant) and isinstance(n.value, str) and "is not defined: " in n.value]
    return out


def test_one_predicate_one_raise() -> None:
    root = sp.ORPHEUS / "numerics"
    texts = {str(p.relative_to(root)): p.read_text() for p in sorted(root.rglob("*.py"))}
    assert len(texts) > 20 and "space.py" in texts, "the census ranges over the numerics tree"
    planted = dict(texts)
    planted["space.py"] = sp.with_statement_appended_to_method(texts["space.py"], "TensorSpace", "riesz", "raise ValueError(f'riesz is not defined: {1}')")
    assert len(_census(planted)) == len(_census(texts)) + 1, "control: riesz's old raise restored is not counted"
    real = _census(texts)
    assert real == [("space.py", "formless_refusal")], f"the refusal message is composed in {real}, expected one place, TensorSpace.formless_refusal"
    cls = sp.klass(_space_tree(texts["space.py"]), "TensorSpace")
    raisers = [n for n in ast.walk(sp.method(cls, "formed_labels_in")) if isinstance(n, ast.Raise)]
    assert any(ast.unparse(r.exc) == "ValueError(refusal)" for r in raisers) and "formless_refusal(" in ast.unparse(sp.method(cls, "formed_labels_in")), "formed_labels_in does not raise formless_refusal's value"
    for verb in ("riesz", "flat_on", "sharp_on"):
        assert _uses_parse(sp.method(cls, verb)), f"TensorSpace.{verb} does not call formed_labels_in"


@pytest.mark.verifies("spaces-formless-refusal")
@pytest.mark.parametrize("name", ["sn.bulk", "dm.bulk", "hp"])
def test_riesz_on_a_formless_label_has_the_shared_tail(name: str) -> None:
    V = fx.space(name)
    with pytest.raises(ValueError) as caught:
        V.riesz(on=frozenset({"energy"}))
    _refused(caught.value, "riesz")


@pytest.mark.parametrize("verb", ["flat_on", "sharp_on"])
@pytest.mark.parametrize("name", fx.BULK_NAMES)
def test_the_coordinate_verbs_refuse_a_typed_element_alike(name: str, verb: str) -> None:
    """``flat_on`` and ``sharp_on`` take coordinates on the tensor arm: a typed member is refused with the same message by both (``sharp_on`` read ``NotInCoordinateSpace`` on a typed element before), and the coordinates are admitted."""
    V = fx.space(name)
    E = V.euclidean()
    x = fx.draws(E, 1)[0]
    member = E.member(x)
    with pytest.raises(TypeError, match=f"{verb} takes coordinates"):
        getattr(E, verb)(member, E.labels)
    getattr(E, verb)(x, E.labels)  # the admitted leg: the coordinates themselves
