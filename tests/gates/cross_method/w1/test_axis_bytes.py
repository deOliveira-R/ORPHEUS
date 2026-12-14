r"""N12 (#794), G15's host-independent gate: the readers read the generating bytes.

On each of the 61 rules, the nodes, the weights and the level indices read THROUGH the axis (``axis.index_set.nodes``, ``axis.form.weights``, ``axis.index_set.levels``) equal the bytes of the generating rule
(``q.nodes``, ``q.weights``, ``q.level_indices``). The row compares a read with the generator on the same host, so it is exact on any host. The 92-leaf byte instrument of the N11b opening
(``scratch/ontology/w1/open/N11b/m5_p7_bits.py``) is a scratch instrument read at the build commits C1 and C2 and is not a test.

First red at the base: ``Axis`` has no ``index_set`` (the nodes and weights read through ``axis.nodes`` and ``axis.form`` are green at the base, which is why the clause is read through the index set).
Mutation: the pair's quadrature always the counting one (``MUT=rule_counting`` of the instrument, 16 of 92 leaves differ): here the weights clause reds on every rule whose weights are not ones.
"""

from __future__ import annotations

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _axis_form_population as pop

pytestmark = pytest.mark.foundation

N_RULES, N_LEVELLED = 61, 38


def _bytes(a: object) -> bytes:
    return np.ascontiguousarray(a).tobytes()


def test_the_readers_read_the_generating_bytes() -> None:
    from orpheus.numerics.axis import Axis

    n = levelled = 0
    bad: list[str] = []
    no_index_set = 0
    for name, build in pop._rules():
        q = build()
        axis = Axis.of_quadrature(q)
        n += 1
        try:
            index_set = axis.index_set
        except AttributeError:
            no_index_set += 1
            continue
        levels = getattr(axis.formed, "levels", None)  # derived at the rank of the rule (Q30): a Points has none, the stored Quadrature has them
        if _bytes(index_set.nodes) != _bytes(q.nodes) or _bytes(axis.form.weights) != _bytes(q.weights):
            bad.append(f"{name}: nodes or weights")
            continue
        generating = q.level_indices
        if levels is None:
            # a rule with no declared fibration is ONE level (the slab convention of ``Quadrature.level_indices``)
            if len(generating) != 1 or _bytes(generating[0]) != _bytes(np.arange(q.n_points)):
                bad.append(f"{name}: a rule with no levels is not one level of every ordinate")
            continue
        if levels is not None:
            levelled += 1
            if len(levels.level_indices) != len(generating) or any(_bytes(a) != _bytes(b) for a, b in zip(levels.level_indices, generating, strict=True)):
                bad.append(f"{name}: level indices")
    problems = []
    if n != N_RULES:
        problems.append(f"the population holds {n} rules, expected {N_RULES}")
    if no_index_set:
        problems.append(f"{no_index_set} of {n} axes have no index_set: the readers cannot read the generating bytes through the axis")
    if bad:
        problems.append(f"{len(bad)} of {n} rules read other bytes than the generator's: {bad[:3]}")
    if not no_index_set and levelled != N_LEVELLED:
        problems.append(f"{levelled} rules carry levels, expected {N_LEVELLED}")
    if problems:
        pytest.fail("\n".join(problems))
