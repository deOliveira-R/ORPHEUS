r"""N12 (#794), the one door law of the four boundary-carrier families: G6, G12 and G16 (spec 7.12-c, Q6, Q11, Q13).

The doors are ``if __debug__:`` blocks of ``transport/fields/_bases.py`` (the role classes' constructors) that call four predicates of ``numerics/trace.py``. A row that reads a door runs a PLAIN child (``sys.executable``,
``PYTHONOPTIMIZE`` removed from the child's environment): under ``-O`` the door is stripped and the row would read nothing. The law (after the unit): a space is admitted by a role class iff every leg has the family's content and every
slot is of kind MEASURE, so the sum, ``euclidean()`` and ``counting()`` are admitted and ``dual()`` and ``functions()`` are refused, on 20 cells (4 families x 5 images) of the 40 face sums; the foreign column (each class offered the
other families' 40 sums, 120 offers) is refused; and the 21st cell (the scalar class offered the two-ordinate angular face trace) is refused by the typed hemispheric support.

First reds at the base (``scratch/ontology/w1/open/794/m2_draft_base.out``, ``m2_p9_angular_twin.py``, ``m2_p14_twopoint.py``): 7 of 20 cells disagree with the law (angular ``dual``, ``counting``, ``functions``; radial interior and boundary
``dual`` and ``functions``) and the 21st cell ADMITS (G6); the door answers the angular trace and its hand-built ``of_measure`` twin differently on 25 of 25 equal spaces (G16). G12 is green at the base: its mutation is the planted site.

Mutations: G6, ``_is_primal`` dropped from ``carries`` (``dual()`` and ``functions()`` admit, red 8 of 20) and the hemispheric support check dropped (the 21st cell admits); G16, a face index put back on the axis (red 25 of 25);
G12, an ``of_pairs`` with face keys added in a copy of another module (``test_the_census_reads_a_planted_site``).
"""

from __future__ import annotations

import ast
import collections
import functools
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]
ORPHEUS = ROOT / "orpheus"

IMAGES = ("S", "euclidean", "counting", "dual", "functions")
EXPECTED = {"S": "admit", "euclidean": "admit", "counting": "admit", "dual": "refuse", "functions": "refuse"}
FAMILIES = ("angular", "scalar", "radial_interior", "radial_boundary")

CHILD = r"""
import json, sys, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, sys.argv[1])
import numpy as np
if not __debug__:
    raise RuntimeError("the child must run under the plain interpreter: its doors are the object read")
from orpheus.numerics import trace as T
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Factor
from orpheus.numerics.metric import DiagonalMetric
from orpheus.numerics.quadrature.directional import Quadrature
from orpheus.numerics.space import TensorSpace
from tests.gates.cross_method.w1 import _face_carrier_population as fp
from tests.gates.cross_method.w1 import _n12_population as pop12


def offer(cls, space):
    try:
        cls(values=np.ones(int(space.n_coordinates)), space=space)
        return "admit"
    except TypeError:
        return "refuse"
    except Exception as error:
        return "error:" + type(error).__name__


sums = fp.face_sums()
out = {"cells": {}, "n_sums": len(sums), "foreign": [0, 0], "foreign_admitted": []}
for name, family, S in sums:
    cls = fp.flux_class(family)
    images = {"S": S, "euclidean": S.euclidean(), "counting": S.counting(), "dual": S.dual(), "functions": S.functions()}
    for what, W in images.items():
        out["cells"].setdefault(family + "|" + what, []).append(offer(cls, W))
    for other in ("angular", "scalar", "radial_interior", "radial_boundary"):
        if other != family:
            out["foreign"][1] += 1
            if offer(fp.flux_class(other), S) == "refuse":
                out["foreign"][0] += 1
            else:
                out["foreign_admitted"].append(name + " -> " + other)
# the 21st cell: the scalar class offered the two-ordinate ANGULAR face trace (the scalar trace's shape (2,), the angular face axis)
S0 = next(S for n, f, S in sums if f == "scalar")
face_axis = pop12.face_axis(Quadrature.gauss_legendre(n_ordinates=2), 0)
pairs = []
for label, s in S0.summands:
    pairs.append((label, TensorSpace.of_axes(*(Factor(face_axis, f.variance, f.sk) if f.axis.label == "angular" else f for f in s.factors))))
out["cell21"] = offer(fp.flux_class("scalar"), DirectSumSpace.of_pairs(tuple(pairs)))
# the twins (G16): the angular trace and its hand-built twin, the hemispheric trace and its bare two-point twin
twins = {"n": 0, "equal": 0, "same_answer": 0, "same_predicate": 0}
for name, family, S in sums:
    if family != "angular":
        continue
    pairs = []
    for label, s in S.summands:
        pairs.append((label, TensorSpace.of_axes(*(Factor(pop12.twin_axis(f.axis), f.variance, f.sk) if f.axis.label == "angular" else f for f in s.factors))))
    Stw = DirectSumSpace.of_pairs(tuple(pairs))
    cls = fp.flux_class("angular")
    twins["n"] += 1
    twins["equal"] += Stw == S
    twins["same_answer"] += offer(cls, S) == offer(cls, Stw)
    twins["same_predicate"] += T.is_angular_trace(S) == T.is_angular_trace(Stw)
out["twins"] = twins
bare = pop12.bare_axis("angular", (2,), DiagonalMetric(np.ones(2)))
pairs = []
for label, s in S0.summands:
    pairs.append((label, TensorSpace.of_axes(*(Factor(bare, f.variance, f.sk) if f.axis.label == "angular" else f for f in s.factors))))
Sb = DirectSumSpace.of_pairs(tuple(pairs))
cls = fp.flux_class("scalar")
out["hemispheric"] = {"identity_differs": Sb != S0, "answers": [offer(cls, S0), offer(cls, Sb)]}
print(json.dumps(out))
"""


@functools.cache
def _child() -> dict:
    env = {k: v for k, v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    r = subprocess.run([sys.executable, "-c", CHILD, str(ROOT)], env=env, cwd=ROOT, capture_output=True, text=True, timeout=900)
    if r.returncode != 0:
        pytest.fail(f"the plain child exited {r.returncode}: {r.stderr[-600:]}")
    return json.loads(r.stdout.strip().splitlines()[-1])


@pytest.mark.catches("ERR-131")
def test_the_one_door_law_on_the_twenty_cells_and_the_twenty_first() -> None:
    """G6. In a plain child the four role flux classes, constructed raw on the 40 face sums and their images: ``S``, ``euclidean()`` and ``counting()`` are admitted, ``dual()`` and ``functions()`` are refused, in 20 of 20
    cells and on 40 of 40 sums; the foreign column refuses 120 of 120 offers; the 21st cell (the scalar class offered the two-ordinate angular face trace) refuses."""
    out = _child()
    problems: list[str] = []
    if out["n_sums"] != 40 or len(out["cells"]) != 20:
        problems.append(f"the population holds {out['n_sums']} sums and {len(out['cells'])} cells, expected 40 and 20")
    wrong = {cell: sorted(set(answers)) for cell, answers in out["cells"].items() if set(answers) != {EXPECTED[cell.split("|")[1]]}}
    if wrong:
        problems.append(f"{len(wrong)} of 20 cells disagree with the law: {wrong}")
    refused, offers = out["foreign"]
    if offers != 120 or refused != offers:
        problems.append(f"the foreign column refuses {refused} of {offers} offers, expected 120 of 120: {out['foreign_admitted'][:3]}")
    if out["cell21"] != "refuse":
        problems.append(f"the 21st cell (the scalar class offered the two-ordinate angular face trace): {out['cell21']}, expected refuse")
    if problems:
        pytest.fail("\n".join(problems))


def test_equal_spaces_are_answered_alike() -> None:
    """G16. In a plain child, the 25 angular traces and their ``of_measure`` twins (equal spaces, 25 of 25) get the same answer from the door (the class constructor and the predicate); the hemispheric trace differs from its twin on a
    bare two-point axis of the same label and a ones form in identity and in answer."""
    out = _child()
    twins, hemispheric = out["twins"], out["hemispheric"]
    problems: list[str] = []
    if twins["n"] != 25 or twins["equal"] != 25:
        problems.append(f"the twins: {twins['n']} sums, {twins['equal']} equal to their twin, expected 25 of 25 (the control is vacuous)")
    if twins["same_answer"] != twins["n"]:
        problems.append(f"the door answers {twins['n'] - twins['same_answer']} of {twins['n']} equal twin pairs differently (class constructor)")
    if twins["same_predicate"] != twins["n"]:
        problems.append(f"the door answers {twins['n'] - twins['same_predicate']} of {twins['n']} equal twin pairs differently (predicate)")
    if not hemispheric["identity_differs"]:
        problems.append("the hemispheric trace equals its bare two-point twin")
    if hemispheric["answers"] != ["admit", "refuse"]:
        problems.append(f"the hemispheric trace and its bare twin get the answers {hemispheric['answers']}, expected ['admit', 'refuse']")
    if problems:
        pytest.fail("\n".join(problems))


#: The production calls that build a direct sum, by ``(file, function, callee)``: the ONE mint of a face-keyed sum is ``numerics/trace.py::_sum_of``; the others key their legs by constants of the sum's own labels (``BULK``, ``TRACE``,
#: ``INTERIOR``, ``BOUNDARY``, the system labels, the radial leg keys) or re-mint a sum's own summands inside the sum algebra (``direct_sum.py``) or in a coupled system. A call in any OTHER function is a second mint,
#: whatever spelling its keys take (a comprehension over ``.key``, a literal, labels zipped from a trace, a list built in a loop, a trace's summands re-keyed, ``with_summand``).
DECLARED_SUM_BUILDERS = collections.Counter({
    ("diffusion/augmented_mesh.py", "full_field_space", "of_pairs"): 1,
    ("numerics/coupled_system.py", "space", "of_pairs"): 1,
    ("numerics/coupled_system.py", "__init__._zero_primal", "with_summand"): 1,
    ("numerics/coupled_system.py", "__init__", "of_pairs"): 1,
    ("numerics/direct_sum.py", "of", "of_pairs"): 1,
    ("numerics/direct_sum.py", "of_pairs", "DirectSumSpace"): 1,
    ("numerics/direct_sum.py", "with_carrier", "DirectSumSpace"): 1,
    ("numerics/direct_sum.py", "with_summand", "of_pairs"): 1,
    ("numerics/direct_sum.py", "_make_dual", "of_pairs"): 1,
    ("numerics/direct_sum.py", "_flip", "of_pairs"): 1,
    ("numerics/direct_sum.py", "_completion", "of_pairs"): 1,
    ("numerics/spaces/radial_characteristic_space.py", "_radial_sum", "of_pairs"): 1,
    ("numerics/trace.py", "_sum_of", "of_pairs"): 1,
    ("sn/coupled_system.py", "build_within_group_system", "of_pairs"): 2,  # two sums of one system, one call each
    ("sn/operators/windowing.py", "__init__", "of_pairs"): 1,
    ("sn/problem.py", "radial_characteristic_field_space", "of_pairs"): 1,
    ("sn/problem.py", "full_field_space", "of_pairs"): 1,
    ("transport/full_field.py", "space", "of_pairs"): 1,
    ("transport/operators/angular_lift.py", "on_moment_domain", "of_pairs"): 1,
})


def sum_build_sites(sources: dict[str, str]) -> collections.Counter[tuple[str, str, str]]:
    """Every call that builds a direct sum, in EVERY spelling, as ``(file, enclosing function path, callee)`` with its MULTIPLICITY (module level is ``<module>``): ``…of_pairs(…)``, ``DirectSumSpace(…)``,
    ``DirectSumSpace.of(…)``, ``….with_summand(…)`` and ``dataclasses.replace(x, summands=…)``. A second call inside an already declared builder raises its count and is a site."""
    out: collections.Counter[tuple[str, str, str]] = collections.Counter()

    class Walk(ast.NodeVisitor):
        def __init__(self, name: str) -> None:
            self.name, self.stack = name, []

        def visit_FunctionDef(self, node: ast.FunctionDef) -> None:
            self.stack.append(node.name)
            self.generic_visit(node)
            self.stack.pop()

        visit_AsyncFunctionDef = visit_FunctionDef  # type: ignore[assignment]

        def visit_Call(self, node: ast.Call) -> None:
            f = node.func
            called = f.attr if isinstance(f, ast.Attribute) else f.id if isinstance(f, ast.Name) else None
            if called == "of" and isinstance(f, ast.Attribute) and getattr(f.value, "id", "") == "DirectSumSpace":
                called = "DirectSumSpace.of"
            if called == "replace" and any(kw.arg == "summands" for kw in node.keywords):
                called = "replace(summands=)"
            if called in ("of_pairs", "DirectSumSpace", "DirectSumSpace.of", "with_summand", "replace(summands=)"):
                out[(self.name, ".".join(self.stack) or "<module>", called)] += 1
            self.generic_visit(node)

    for name, text in sources.items():
        Walk(name).visit(ast.parse(text))
    return out


def face_mint_sites(sources: dict[str, str]) -> list[tuple[str, int]]:
    """The calls of ``trace_space`` and ``hemispheric_trace``, the two builders of a face sum, by name (definitions are not calls)."""
    out = []
    for name, text in sources.items():
        for node in ast.walk(ast.parse(text)):
            if isinstance(node, ast.Call):
                f = node.func
                called = f.id if isinstance(f, ast.Name) else f.attr if isinstance(f, ast.Attribute) else None
                if called in ("trace_space", "hemispheric_trace"):
                    out.append((name, node.lineno))
    return out


def _sources() -> dict[str, str]:
    return {str(p.relative_to(ORPHEUS)): p.read_text() for p in sorted(ORPHEUS.rglob("*.py"))}


def test_the_trace_builder_is_the_only_face_sum_mint() -> None:
    """G12, repaired at the amendment (Q37). An ``ast`` pass over ``orpheus/`` (411 files): every call that builds a direct sum (``of_pairs``, ``DirectSumSpace(``, ``with_summand``) is in one of the 19 declared
    ``(file, function, callee)`` builders, of which ``numerics/trace.py::_sum_of`` is the one that keys a sum by faces, and ``trace_space`` and ``hemispheric_trace`` are called at exactly 2 production sites, both in
    ``transport/phase_spaces.py``. The census read ONE spelling of a face-keyed mint (a comprehension over ``.key``) and missed 4 of 4 others and ``with_summand``; it now reads the callee, whatever the keys."""
    sources = _sources()
    sites, mints = sum_build_sites(sources), face_mint_sites(sources)
    problems: list[str] = []
    if len(sources) < 400:
        problems.append(f"the pass read {len(sources)} files, expected the 411 of orpheus/ (the census is vacuous)")
    if sites != DECLARED_SUM_BUILDERS:
        problems.append(f"direct sums are built outside the declared builders: extra {sorted(sites - DECLARED_SUM_BUILDERS)}; missing {sorted(DECLARED_SUM_BUILDERS - sites)}")
    if len(mints) != 2 or {f for f, _ in mints} != {"transport/phase_spaces.py"}:
        problems.append(f"trace_space and hemispheric_trace are called at {len(mints)} sites, expected 2 in transport/phase_spaces.py: {mints}")
    if problems:
        pytest.fail("\n".join(problems))


PLANTED_SPELLINGS = {
    "comprehension": "def _p(faces, ss):\n    return DirectSumSpace.of_pairs(tuple((face.key, s) for face, s in zip(faces, ss)))\n",
    "loop-built list": "def _p(faces, ss):\n    pairs = []\n    for face, s in zip(faces, ss):\n        pairs.append((face.key, s))\n    return DirectSumSpace.of_pairs(tuple(pairs))\n",
    "literal face key": "def _p(s):\n    return DirectSumSpace.of_pairs(((\"xmin\", s),))\n",
    "keys from a trace": "def _p(trace, ss):\n    return DirectSumSpace.of_pairs(tuple(zip(trace.summand_labels, ss)))\n",
    "summands of a trace re-keyed": "def _p(trace, f):\n    return DirectSumSpace.of_pairs(tuple((key, f(s)) for key, s in trace.summands))\n",
    "with_summand": "def _p(trace, s):\n    return trace.with_summand(\"xmin\", s)\n",
    "direct constructor": "def _p(pairs):\n    return DirectSumSpace(summands=tuple(pairs))\n",
    "dataclasses.replace of the summands": "def _p(trace, pairs):\n    return dataclasses.replace(trace, summands=tuple(pairs))\n",
    "DirectSumSpace.of by keyword": "def _p(s):\n    return DirectSumSpace.of(xmin=s)\n",
}


@pytest.mark.parametrize("spelling", list(PLANTED_SPELLINGS))
def test_the_census_reads_a_planted_site(spelling: str) -> None:
    """The positive control of G12 (X1), the mutation read on a copy: a copy of ``sn/problem.py`` with a second sum built in each of the 9 spellings (the 3 the amended census still missed, ``dataclasses.replace(trace, summands=)`` and ``DirectSumSpace.of(xmin=s)``, among them) is read by the census, named,
    and a second ``trace_space`` mint is read by the mint census."""
    sources = _sources()
    planted = dict(sources)
    planted["sn/problem.py"] = sources["sn/problem.py"] + "\n\n" + PLANTED_SPELLINGS[spelling] + "\n\ndef _planted_mint(faces, q, e):\n    return trace_space(faces, q, e)\n"
    extra = sum_build_sites(planted) - sum_build_sites(sources)
    if len(extra) != 1 or next(iter(extra))[:2] != ("sn/problem.py", "_p"):
        pytest.fail(f"the planted '{spelling}' was not found exactly once: {sorted(extra)}")
    if len(face_mint_sites(planted)) != len(face_mint_sites(sources)) + 1:
        pytest.fail("the planted mint moved the count by other than one")


def test_the_census_reads_a_second_call_inside_a_declared_builder() -> None:
    """The third spelling the census missed: a second ``of_pairs`` inside an already declared builder (``numerics/trace.py::_sum_of``) raises that builder's count from 1 to 2, so it is a site (a set of
    ``(file, function, callee)`` collapsed it)."""
    sources = _sources()
    planted = dict(sources)
    old = "    return DirectSumSpace.of_pairs(tuple((face.key, summand) for face, summand in zip(faces, summands)))\n"
    if old not in sources["numerics/trace.py"]:
        pytest.fail("CENSUS BROKEN: the body of _sum_of moved, the plant cannot be placed")
    planted["numerics/trace.py"] = sources["numerics/trace.py"].replace(old, "    _second = DirectSumSpace.of_pairs(())\n" + old, 1)
    extra = sum_build_sites(planted) - sum_build_sites(sources)
    if dict(extra) != {("numerics/trace.py", "_sum_of", "of_pairs"): 1}:
        pytest.fail(f"the second call inside the declared builder was not found as one extra: {dict(extra)}")
