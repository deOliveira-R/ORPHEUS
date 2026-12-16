"""Capture ``CHART_CONTAINS`` and ``SUBGROUP_VERBS``: the two retiring oracles of the realization unit, read on the tree that still holds them.

Run from the repository root on the commit before the one that gives ``Realization`` its new fields; it rewrites
``chart_contains.py`` and ``subgroup_verbs.py`` beside it::

    PYTHONPATH=. .venv/bin/python tests/gates/geometry/_tables/capture_u2.py

``CHART_CONTAINS`` holds, for each of the 26 motions of ``motions_u2.py``, the membership in ``Chart(CARTESIAN)``,
``Chart(CYLINDRICAL)`` and ``Chart(SPHERICAL)`` (the three columns the chart answers) and the hand predicate of the fourth column.
The script refuses to write unless the four columns equal the literal strings of ``motions_u2.py``.

``SUBGROUP_VERBS`` holds, for the 27 groups ``Cn(1)`` to ``Cn(6)``, ``Dnh(1)`` to ``Dnh(6)``, ``Mirror``, ``SO2`` and ``O2`` about
x, y and z, and the six singletons, the verbs of ``SubgroupOfO3``: ``name``; ``dim``; ``contains_element`` on the linear parts of the
26 motions; ``is_trivial``; ``generic_images`` at (0.3, 0.5, 0.7) as a sorted tuple of rounded rows, a refusal recorded as the
name of the exception class; ``generic_orbit_dimension`` at three points; ``is_normalised_by`` on the linear parts; ``rotation_axis``;
``mirror_axis``; ``orbit_stabiliser.name``; ``normalises`` and ``contains`` on every ordered pair of the 27; and
``is_subset_of_product`` for gamma in {Trivial, Mirror('z'), Dnh(2)} and kappa over the 27.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import orpheus
from orpheus.geometry.chart import Chart
from orpheus.geometry.coord import CoordSystem
from orpheus.geometry.symmetry import SubgroupOfO3 as S
from tests.gates.geometry._tables.motions_u2 import motions_with_membership

GROUP_NAMES = (
    *(f"Cn({n})" for n in range(1, 7)),
    *(f"Dnh({n})" for n in range(1, 7)),
    *(f"Mirror({a})" for a in "xyz"),
    *(f"SO2({a})" for a in "xyz"),
    *(f"O2({a})" for a in "xyz"),
    "Trivial", "Dinfh", "Oh", "Ih", "SO3", "O3",
)
POINTS = ((0.4, 0.3, 0.2), (-0.7, 0.2, 0.5), (0.1, -0.6, 0.3))
GENERIC = ((0.3, 0.5, 0.7),)


def old_group(name: str) -> S:
    table = {"Trivial": S.Trivial, "Dinfh": S.Dinfh, "Oh": S.OctahedralOh, "Ih": S.IcosahedralIh, "SO3": S.SO3, "O3": S.O3}
    if name in table:
        return table[name]
    family, arg = name[:-1].split("(")
    return {"Cn": lambda a: S.Cn(int(a)), "Dnh": lambda a: S.Dnh(int(a)), "Mirror": S.Mirror, "SO2": S.SO2, "O2": S.O2}[family](arg)


def call(f):
    try:
        return f()
    except Exception as ex:  # a refusal is part of the record
        return type(ex).__name__


def hand_fourth_column(m) -> bool:
    lin = np.asarray(m.linear_part.linear)
    ok_lin = np.allclose(lin, np.eye(3), atol=1e-9) or np.allclose(lin, np.diag([1.0, 1.0, -1.0]), atol=1e-9)
    t = np.asarray(m.translation)
    return bool(ok_lin and abs(t[0]) <= 1e-9 and abs(t[1]) <= 1e-9)


def rows() -> list[str]:
    out = []
    for name, m, want in motions_with_membership():
        cols = "".join("T" if Chart(c).contains(m) else "F" for c in (CoordSystem.CARTESIAN, CoordSystem.CYLINDRICAL, CoordSystem.SPHERICAL))
        cols += "T" if hand_fourth_column(m) else "F"
        if cols != want:
            raise SystemExit(f"{name}: captured {cols}, literal {want}")
        out.append(f"    ({name!r}, {cols!r}),")
    return out


def verbs() -> dict[str, dict[str, object]]:
    lin = [m.linear_part for _, m, _ in motions_with_membership()]
    groups = {k: old_group(k) for k in GROUP_NAMES}
    gamma = (S.Trivial, S.Mirror("z"), S.Dnh(2))
    out: dict[str, dict[str, object]] = {}
    for k, g in groups.items():
        gi = call(lambda: g.generic_images(np.array(GENERIC)))
        row: dict[str, object] = {
            "name": call(lambda: g.name),
            "dim": call(lambda: g.dim),
            "contains_element": tuple(bool(g.realization.contains_element(m)) for m in lin),
            "is_trivial": call(lambda: g.is_trivial),
            "generic_images": gi if isinstance(gi, str) else tuple(sorted(tuple(float(x) + 0.0 for x in np.round(a.ravel(), 12)) for a in gi)),
            "generic_orbit_dimension": call(lambda: g.generic_orbit_dimension(np.array(POINTS))),
            "is_normalised_by": tuple(call(lambda: g.is_normalised_by(m)) for m in lin),
            "rotation_axis": call(lambda: g.rotation_axis),
            "mirror_axis": call(lambda: g.mirror_axis),
            "orbit_stabiliser_name": call(lambda: g.orbit_stabiliser.name),
            "normalises": tuple(call(lambda: g.normalises(h)) for h in groups.values()),
            "contains": tuple(call(lambda: g.contains(h)) for h in groups.values()),
            "is_subset_of_product": tuple(call(lambda: g.is_subset_of_product(gamma=G, kappa=K)) for G in gamma for K in groups.values()),
        }
        out[k] = row
    return out


def main() -> None:
    assert Path(orpheus.__file__).resolve().is_relative_to(Path.cwd().resolve()), orpheus.__file__
    here = Path(__file__).parent
    head = ['"""``CHART_CONTAINS``: the membership the retiring chart answered for the 26 motions of ``motions_u2.py``.', "",
            "Captured by ``capture_u2.py`` beside this file. Each row is ``(motion name, four-letter membership)``; the letters are the", "slab, the 1-D cylinder, the sphere and the 2-D Cartesian group.",
            '"""', "from __future__ import annotations", "", "CHART_CONTAINS: tuple[tuple[str, str], ...] = ("]
    (here / "chart_contains.py").write_text("\n".join(head + rows() + [")"]) + "\n")
    v = verbs()
    head = ['"""``SUBGROUP_VERBS``: the verbs of ``SubgroupOfO3`` on its 27 named groups, before the class gives way to ``Realization``.', "",
            "Captured by ``capture_u2.py`` beside this file (read its docstring for the arguments of each verb). The key is the", "group's constructor as written in the script; a refusal is the name of the exception class.",
            '"""', "from __future__ import annotations", "", "from typing import Any", "", "SUBGROUP_VERBS: dict[str, dict[str, Any]] = {"]
    body = []
    for k, row in v.items():
        body.append(f"    {k!r}: {{")
        for name, val in row.items():
            body.append(f"        {name!r}: {val!r},")
        body.append("    },")
    (here / "subgroup_verbs.py").write_text("\n".join(head + body + ["}"]) + "\n")
    print("written", len(v), "groups")


if __name__ == "__main__":
    main()
