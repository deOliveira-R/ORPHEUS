r"""N12 (#794), the identity of an axis: G5 and G21 (spec 7.12-c), and the roster's attribution (finding (d)).

The digest of each of the 610 axes of ``_n12_population.population_610`` equals a record file, ``axis_digests_794.json``, taken from the PRE-BUILD variant measurement of the unit (the bare axes as points on their finite
supports, a cut keyed on its parent's index-set digest, the ``fibration`` part): a record taken on the built tree would bake in whatever the tree produces, a left-in transitional clause included. The moves it records are
442 of 610: bare energy 116, hemispheric 6, other bare 36, restricted tiers 74, fibration 210. ``FromMeasure`` axes (80) and the 38 axes of the 84-axis inventory that are rule or measure axes are not among the Q17 moves.

Host: a digest is the content digest of this project's own convention (``ContentIdentity``); the nodes of a rule enter it as float bytes, so the row is read on the host the record was taken on (macOS arm64) and is listed in
CI with that caveat (the Gauss rules are correctly rounded, the Lebedev and level-symmetric tables are literals; the rows' reading on the Linux runner is the build's first CI read).

Mutations: the support of a bare axis dropped (red 158 of 610); the ``fibration`` part added unconditionally (red on the 88 ``FromQuadrature`` axes that declare none, 298 minus 210); the clause restored in a copy (a finite-support
``Points`` reporting ``None`` to the identity), red 158 of 158.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from tests.gates.cross_method.w1 import _n12_population as pop12

pytestmark = pytest.mark.foundation

RECORD = json.loads((Path(__file__).parent / "axis_digests_794.json").read_text())
EIGHT = ("label", "shape", "restriction", "form", "kind", "support", "nodes", "layout")
N_AXES, N_MOVED, N_FIBRATION, N_BARE = 610, 442, 210, 158


def _fail(lines: list[str]) -> None:
    if lines:
        pytest.fail("\n".join(lines))


def _digest(axis: Any) -> str:
    return axis.content_digest.hex()[:16]


def _is_bare(key: str) -> bool:
    """A finite-support axis of the population, named by the population's own structure (never by what the axis reports): the energy axes, the ``cells`` and ``corner`` axes of the radial sums and the two-point
    ``angular`` axis of the diffusion scalar trace. 158 of the 610."""
    label = key.rsplit("/", 1)[-1]
    return label in ("energy", "cells", "corner") or (key.startswith("diffusion.") and label == "angular")


def _part_names(axis: Any) -> tuple[str, ...]:
    return tuple(name for name, _ in axis.content_parts())


def _expected_names(axis: Any) -> tuple[str, ...]:
    from orpheus.numerics.axis import EnergyAxis

    fibration = getattr(axis.index_set, "fibration", None)
    return EIGHT + (("edges",) if isinstance(axis, EnergyAxis) else ()) + (("fibration",) if fibration is not None else ())


def test_the_digests_are_the_recorded_ones_and_the_kind_separates() -> None:
    """G5. (a) The digest of each of the 610 axes equals the record's (442 differ at the base: the fibration part adds 210, the bare and restricted classes 232), and the 13 production space names equal the record's (13 of 13
    differ at the base: every space has a bare energy axis); (b) the typed hemispheric axis is equal neither to a two-point ``cells`` axis nor to a hand-declared two-point axis of the same label with a ones form, and its support is
    ``IndexSet("hemispheres", 2)``; (c) the part list is the eight names of today (plus ``edges`` on an energy axis) and ``fibration`` only where a rule declares one, on exactly 210 axes; (d) is
    ``test_the_roster_attribution_declares_the_co_moved_parts``."""
    from orpheus.numerics.index_set import IndexSet
    from orpheus.numerics.metric import DiagonalMetric

    problems: list[str] = []
    axes = pop12.population_610()
    record = RECORD["axes"]
    if list(axes) != list(record):
        problems.append(f"the population's keys are not the record's: {len(axes)} against {len(record)}")
    differ = [k for k, a in axes.items() if _digest(a) != record.get(k)]
    if differ:
        problems.append(f"{len(differ)} of {len(axes)} axis digests differ from the record taken on the variant (expected moves {N_MOVED}): {differ[:3]}")
    names = {n: V.name for n, V in pop12.spaces13().items()}
    moved_names = [n for n in names if names[n] != RECORD["spaces"].get(n)]
    if moved_names:
        problems.append(f"{len(moved_names)} of {len(names)} space names differ from the record")
    # (b) the typed hemispheric axis
    scalar = next(S for name, family, S in pop12.fp.face_sums() if family == "scalar")
    hemispheric = scalar.summands[0][1].axis("angular")
    twin = pop12.bare_axis("angular", (2,), DiagonalMetric(np.ones(2)))
    cells = pop12.bare_axis("cells", (2,), DiagonalMetric(np.ones(2)))
    if hemispheric == twin:
        problems.append("the hemispheric axis equals its hand-declared two-point twin of the same label and a ones form")
    if hemispheric == cells:
        problems.append("the hemispheric axis equals a two-point cells axis")
    if hemispheric.support != IndexSet("hemispheres", 2):
        problems.append(f"the hemispheric axis's support is {hemispheric.support!r}, expected IndexSet('hemispheres', 2)")
    # (c) the part list
    try:
        from orpheus.numerics.measure import Points  # the class the fibration part belongs to

        wrong = [k for k, a in axes.items() if _part_names(a) != _expected_names(a)]
        with_fibration = sum("fibration" in _part_names(a) for a in axes.values())
        if wrong:
            problems.append(f"{len(wrong)} of {len(axes)} part lists are not the eight names (plus edges, plus fibration where declared): {wrong[:3]}")
        if with_fibration != N_FIBRATION:
            problems.append(f"{with_fibration} axes carry a fibration part, expected {N_FIBRATION}")
        del Points
    except (ImportError, AttributeError) as error:
        problems.append(f"the fibration part cannot be read: {type(error).__name__}: {error}")
    _fail(problems)


def test_a_finite_support_axis_reports_its_support_and_nodes() -> None:
    """G21. Every axis of the 158 bare ones (energy 116, ``cells`` 18, ``corner`` 18, hemispheric 6) reports ``support is not None`` and ``nodes is not None`` to its identity, and its part list is the eight names
    (plus ``edges`` on an energy axis); the transitional clause of the commits C1 and C2 (a finite-support ``Points`` reporting ``None``) is gone."""
    axes = {k: a for k, a in pop12.population_610().items() if _is_bare(k)}
    problems: list[str] = []
    if len(axes) != N_BARE:
        problems.append(f"the population holds {len(axes)} bare axes, expected {N_BARE}")
    silent = [k for k, a in axes.items() if dict(a.content_parts())["support"] is None or dict(a.content_parts())["nodes"] is None]
    if silent:
        problems.append(f"{len(silent)} of {len(axes)} bare axes report None for their support or nodes: {silent[:3]}")
    wrong = [k for k, a in axes.items() if "fibration" in _part_names(a)]
    if wrong:
        problems.append(f"{len(wrong)} bare axes carry a fibration part")
    _fail(problems)


def _moved(a: Any, b: Any) -> set[str]:
    out = set()
    for (name, x), (_, y) in zip(a.content_parts(), b.content_parts(), strict=True):
        same = np.array_equal(np.asarray(x), np.asarray(y)) if isinstance(x, np.ndarray) or isinstance(y, np.ndarray) else x == y
        if not same:
            out.add(name)
    return out


def test_the_roster_attribution_declares_the_co_moved_parts() -> None:
    """The finite-support legs of ``test_content_identity_axis.py`` (the ``Axis`` and ``EnergyAxis`` legs ``label``, ``shape``, ``restriction``, ``nodes``, ``support``; 9 of them move more than the part they name under the
    unit, finding (d)): on a bare axis a change of the label moves ``support`` too (the support is a function of the label and the extent) and a change of the shape moves ``support`` and ``nodes`` too. Read directly on the parts, so it
    holds whatever the roster declares: the roster's 9 legs are re-posed in the build to declare what this row measures."""
    from orpheus.numerics.metric import DiagonalMetric

    base = pop12.bare_axis("spatial", (2,), DiagonalMetric(np.array([1.0, 2.0])))
    relabel = pop12.bare_axis("other", (2,), DiagonalMetric(np.array([1.0, 2.0])))
    reshape = pop12.bare_axis("spatial", (3,), DiagonalMetric(np.array([1.0, 2.0, 3.0])))
    problems = []
    moved_label = _moved(base, relabel)
    moved_shape = _moved(base, reshape)
    if not {"label", "support"} <= moved_label:
        problems.append(f"a change of label moved {sorted(moved_label)}, expected label and support")
    if not {"shape", "support", "nodes"} <= moved_shape:
        problems.append(f"a change of shape moved {sorted(moved_shape)}, expected shape, support and nodes (and form)")
    _fail(problems)
