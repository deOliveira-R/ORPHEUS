r"""N12 amendment (#794), Q37: the door of the angular family refuses the three misuses of a face-keyed sum, with and without ``-O``.

The unit removed a refusal the base had (``SNMethodSpace(trace)`` parsed the trace under ``__debug__`` and refused a leg re-keyed to another axis and a sum of two rules); with the face moved from the axis to the summand's key,
the angular door (:func:`~orpheus.numerics.trace.is_angular_trace`) read neither, so a sum whose face-keyed leg carried the BULK weights (not the face form :math:`|c|\,w`), a leg re-keyed to another face, and a sum of legs of
two rules all constructed an ``AngularBoundaryFlux`` and the operators on it (the review's probes ``p6_bulk_weighted_sum`` and ``p13_base_misuses``). The door now reads CONTENT only: (a) the legs share one point set;
(b) the form of a leg vanishes wherever the cosine of its key's normal does; (c) across legs, ``form / |cosine|`` is one weight vector where two cosines are non-zero.

What the door does not see, and why it is not a gap: a sum whose every leg carries ``f`` on a rule whose cosines are all non-zero IS, by content, the trace of the rule ``f / |c|``, a legitimate other rule; a door
reads content and never provenance (Q11). ``test_the_all_bulk_sum_is_the_honest_trace_of_the_rescaled_rule`` asserts that statement.

The misuses are spelled every way the review found (census spellings of the second mint): ``DirectSumSpace.of_pairs`` with literal keys, with keys zipped from a trace's labels, a list built in a loop, the keys of a
trace re-assigned over its summands, and the public algebra verb ``trace.with_summand``. The predicate answers in a PLAIN child and in a ``-O`` child; the role class (``AngularBoundaryFlux``) refuses in the plain child only
(its door is an ``if __debug__:`` block, the standing rule).

Mutations (read on a copy of the tree): the cross-leg and zero-set conjuncts of ``is_angular_trace`` dropped (every misuse of (b) and (c) admits); the shared-points conjunct dropped (the two-rule sum admits); only the ``array_equal`` arm of the shared-points conjunct dropped (the same-node-count row admits); the counting exemption made per leg (the two counting rows admit).
First reds at ``9181a511d``: every misuse reads ``is_angular_trace == True``, plain and ``-O``.
"""

from __future__ import annotations

import functools
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from orpheus.geometry.face import Face

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]

CHILD = r"""
import json, sys, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, sys.argv[1])
import numpy as np
from orpheus.geometry.face import Face
from orpheus.numerics import trace as T
from orpheus.numerics.axis import Axis
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.numerics.factor import Factor, Subquotient
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.space import TensorSpace
from tests.gates.cross_method.w1 import _face_carrier_population as fp
from tests.gates.sn._test_helpers import face_trace


def bulk_leg(summand, rule):
    "The leg with its angular factor re-minted on the BULK weights of ``rule`` (the face form is |c| w)."
    bulk = Axis.of_quadrature(rule)
    return TensorSpace.of_axes(*(Factor(bulk, f.variance, Subquotient.whole(bulk.shape[0])) if f.axis.label == "angular" else f for f in summand.factors))


def door(space):
    return bool(T.is_angular_trace(space))


def field(space):
    if not __debug__:
        return "stripped"
    cls = fp.flux_class("angular")
    try:
        cls(values=np.ones(int(space.n_coordinates)), space=space)
        return "admit"
    except TypeError:
        return "refuse"
    except Exception as error:
        return "error:" + type(error).__name__


out = {"debug": __debug__, "honest": {}, "misuse": {}}
leb, leb13 = Quadrature.lebedev(17), Quadrature.lebedev(13)
honest_leb = face_trace(leb, (Face(0, -1), Face(0, +1), Face(1, -1)))
problem = fp.angular_problem_builders()["harness.slab.ng2"]()
honest_slab = problem.method_space.trace
sk = honest_slab.summand_labels[0]
cases = {"honest": {"lebedev": honest_leb, "slab": honest_slab}}
mis = {}
# (1) a bulk-weighted leg beside honest legs, in every spelling
b_slab = bulk_leg(honest_slab.summand(sk), problem.quad)
mis["bulk/of_pairs literal"] = DirectSumSpace.of_pairs(tuple((k, b_slab if k == sk else s) for k, s in honest_slab.summands))
mis["bulk/with_summand"] = honest_slab.with_summand(sk, b_slab)
pairs = []
for k, s in honest_slab.summands:
    pairs.append((k, b_slab if k == sk else s))
mis["bulk/loop-built list"] = DirectSumSpace.of_pairs(tuple(pairs))
mis["bulk/lebedev leg"] = honest_leb.with_summand(Face(0, -1), bulk_leg(honest_leb.summand(Face(0, -1)), leb))
# the bulk weights of gauss_legendre(2) are all one: that leg is the counting leg of the rule, and beside an honest leg it is no completion (the exemption is all or none)
gl2 = Quadrature.gauss_legendre(2)
honest_gl2 = face_trace(gl2, (Face(0, -1), Face(0, +1)))
mis["bulk/gauss_legendre(2) leg"] = honest_gl2.with_summand(Face(0, -1), bulk_leg(honest_gl2.summand(Face(0, -1)), gl2))
# one counting leg beside face-weighted legs
mis["counting leg/beside honest legs"] = honest_leb.with_summand(Face(0, -1), honest_leb.summand(Face(0, -1)).counting())
# (2) a leg re-keyed to another face
x = honest_leb.summand(Face(0, -1))
mis["rekey/single leg"] = DirectSumSpace.of_pairs(((Face(1, -1), x),))
mis["rekey/with_summand"] = honest_leb.with_summand(Face(1, -1), x)
mis["rekey/zipped labels"] = DirectSumSpace.of_pairs(tuple(zip(honest_leb.summand_labels, [s for _, s in reversed(honest_leb.summands)])))
mis["rekey/trace.summands re-assigned"] = DirectSumSpace.of_pairs(tuple(zip((Face(1, -1), Face(0, -1), Face(0, +1)), (s for _, s in honest_leb.summands))))
# (3) a sum mixing two rules
mis["two rules/of_pairs"] = DirectSumSpace.of_pairs(((Face(0, -1), honest_leb.summand(Face(0, -1))), (Face(0, +1), face_trace(leb13, (Face(0, +1),)).summand(Face(0, +1)))))
mis["two rules/with_summand"] = honest_leb.with_summand(Face(0, +1), face_trace(leb13, (Face(0, +1),)).summand(Face(0, +1)))
# two rules with the SAME node count on the same support (the shared-points conjunct reads the nodes, not the count)
l3, p23 = Quadrature.lebedev(3), Quadrature.product(2, 3)
mis["two rules/same node count"] = face_trace(l3, (Face(0, -1), Face(0, +1))).with_summand(Face(0, +1), face_trace(p23, (Face(0, +1),)).summand(Face(0, +1)))
out["same_count"] = [int(l3.n_points), int(p23.n_points)]
for name, S in cases["honest"].items():
    out["honest"][name] = {"door": door(S), "field": field(S)}
for name, S in mis.items():
    out["misuse"][name] = {"door": door(S), "field": field(S)}
print(json.dumps(out))
"""


@functools.cache
def _child(optimised: bool) -> dict:
    env = {k: v for k, v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    command = [sys.executable, *(["-O"] if optimised else []), "-c", CHILD, str(ROOT)]
    r = subprocess.run(command, env=env, cwd=ROOT, capture_output=True, text=True, timeout=900)
    if r.returncode != 0:
        pytest.fail(f"the child (optimised={optimised}) exited {r.returncode}: {r.stderr[-800:]}")
    out = json.loads(r.stdout.strip().splitlines()[-1])
    if out["debug"] is optimised:
        pytest.fail(f"the child ran with __debug__={out['debug']}, expected {not optimised}")
    return out


@pytest.mark.parametrize("optimised", [False, True], ids=["plain", "-O"])
def test_the_door_refuses_the_three_misuses_in_every_spelling(optimised: bool) -> None:
    """Q37: ``is_angular_trace`` answers False on each of the 13 misuses (a bulk-weighted leg in 5 spellings, one of them on gauss_legendre(2), a counting leg beside honest legs, a leg re-keyed to another face in 4, a sum of two rules in 3, one of them with the same node count), plain and ``-O``; the two
    honest traces are admitted by it (the control: a door that refuses everything is no door). In the plain child the role class refuses the same sums."""
    out = _child(optimised)
    problems: list[str] = []
    if out["same_count"][0] != out["same_count"][1]:
        problems.append(f"the same-count witness has {out['same_count']} points")
    if len(out["misuse"]) != 13 or len(out["honest"]) != 2:
        problems.append(f"the population holds {len(out['misuse'])} misuses and {len(out['honest'])} honest sums, expected 13 and 2")
    for name, answer in out["honest"].items():
        if answer["door"] is not True or answer["field"] not in ("admit", "stripped"):
            problems.append(f"the honest trace '{name}' is refused: {answer}")
    admitted = [name for name, answer in out["misuse"].items() if answer["door"] is not False]
    if admitted:
        problems.append(f"{len(admitted)} of {len(out['misuse'])} misuses are admitted by is_angular_trace: {admitted}")
    if not optimised:
        built = [name for name, answer in out["misuse"].items() if answer["field"] != "refuse"]
        if built:
            problems.append(f"the angular role class constructs on {len(built)} of {len(out['misuse'])} misuses: {built}")
    if problems:
        pytest.fail("\n".join(problems))


def test_the_all_bulk_sum_is_the_honest_trace_of_the_rescaled_rule() -> None:
    """Q37, what the door does not see, asserted: on the slab Gauss-Legendre rule (every cosine non-zero) the sum whose legs ALL carry the bulk weights of the rule ``q''`` is admitted by the door, and it is EQUAL (same keys,
    same content digest, same hash) to the honest trace of the rule ``q'`` whose weights are ``W / |mu|``, ``W`` the weights of ``q''``: by content the two are one object under two descriptions, which is why a door that
    read provenance would be wrong and a door that reads content cannot refuse it. The measurement over the 25 angular sums is in ``bc-one-door-law``."""
    import numpy as np

    from orpheus.numerics import trace as T
    from orpheus.numerics.axis import Axis
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.factor import Factor, Subquotient
    from orpheus.numerics.metric import DiagonalMetric
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace
    from tests.gates.sn._test_helpers import face_trace

    honest_rule = Quadrature.gauss_legendre(8)
    honest = face_trace(honest_rule, (Face(0, -1), Face(0, +1)))
    mu = np.abs(np.asarray(honest_rule.mean_axis_cosine(0), dtype=float))
    # the weights of q'': the face form of the honest rule, bit for bit, read off the honest legs
    bulk_weights = np.asarray(honest.summand(Face(0, -1)).axis("angular").form.weights, dtype=float)
    bulk_rule = Quadrature(index_set=honest_rule.index_set, form=DiagonalMetric(bulk_weights))
    bulk_axis = Axis.of_quadrature(bulk_rule)
    legs = tuple(
        (key, TensorSpace.of_axes(*(Factor(bulk_axis, f.variance, f.sk) if f.axis.label == "angular" else f for f in s.factors))) for key, s in honest.summands
    )
    all_bulk = DirectSumSpace.of_pairs(legs)
    problems: list[str] = []
    if bool(np.any(mu == 0.0)):
        problems.append("the control is vacuous: the rule has a zero cosine")
    if not T.is_angular_trace(all_bulk):
        problems.append("the door refuses the all-bulk sum: it must read content, and by content this is a trace")
    if all_bulk.summand_labels != honest.summand_labels:
        problems.append("the keys differ")
    if all_bulk != honest or hash(all_bulk) != hash(honest):
        problems.append("the all-bulk sum is not equal (and hash-equal) to the honest trace of the rescaled rule")
    if [leg.axis("angular").content_digest for _, leg in all_bulk.summands] != [leg.axis("angular").content_digest for _, leg in honest.summands]:
        problems.append("the content digests of the angular axes differ")
    if all_bulk.name != honest.name:
        problems.append(f"the space names (they carry the content digest) differ: {all_bulk.name} against {honest.name}")
    if problems:
        pytest.fail("\n".join(problems))
