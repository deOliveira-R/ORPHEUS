r"""DW12 on the real tree: no production module names ``SubgroupOfO3``, every read of a quotient's group calls a verb of the group head, and no production module outside ``orpheus/geometry/symmetry.py`` loads a stored part of the group.

The reading is the done-when script's own predicate (``scan_dw12`` and ``target_dw12`` of
``tools/ontology/w6_donewhen.py``), not a census of this file's. A read is a load of ``.by``, each use of a name bound
from it as the receiver of an attribute, and a ``match`` class pattern with the keyword ``by``; a read is outside the
verbs when the attribute it calls is not one of the group head's verbs; the third member is a file that names
``SubgroupOfO3``. The target is 0 outside the verbs and 0 files.

An instrument reads otherwise only if some realizable state changes its reading (X1), so the planted controls come
first: a ``match`` pattern with ``by=b`` and an alias ``by = self.entry.by`` followed by ``by.mirror_axis`` are each
one read; a read of an attribute that is no verb is one outside the verbs; a source that annotates a field with
``SubgroupOfO3`` is one file; a load of ``component``, ``finite`` or ``lattice`` off a parameter, a local or a chain is
one stored-part load outside the group's module and none inside it. The real-tree test then asserts the reads are not zero
and that the stored-part scan reads the group's own module as positive (a scan that finds nothing reads the same zero as
a clean tree).

First red at the tree where the group head is a separate class: 26 production reads, 1 outside the verbs
(``Quotient.__post_init__`` reads ``.by.dim``) and 13 files naming ``SubgroupOfO3``, so the target is not met.
Mutation (reviewers, on a temporary copy of the one file): the annotation of ``Descent.entry`` in
``orpheus/numerics/basis/descent.py`` re-spelled ``SubgroupOfO3`` reddens the real-tree test and names that file.

Interpreter class U.
"""
from __future__ import annotations

import pathlib

import pytest

from tools.ontology import w6_donewhen as dw

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]


def _read(source: str, rel: str = "orpheus/numerics/planted.py") -> dw.Reading:
    return dw.scan_dw12({rel: dw.parse_source(source)})


def test_the_scan_finds_each_shape_of_read_in_a_planted_source():
    assert _read("def f(q):\n    match q:\n        case Quotient(by=b):\n            return b\n").count == 1
    assert _read("def f(self):\n    by = self.entry.by\n    return by.mirror_axis\n").count == 1
    assert _read("def f(q):\n    return q.by.contains_element(1)\n").count == 1


def test_the_scan_finds_a_read_outside_the_verbs_and_a_file_naming_the_old_head():
    outside = _read("def f(q):\n    return q.by.elements\n")
    assert not dw.target_dw12(outside)
    assert any(m.kind == "outside the verbs" for m in outside.members)
    named = _read("class A:\n    entry: SubgroupOfO3\n")
    assert not dw.target_dw12(named)
    assert [m.kind for m in named.members] == ["SubgroupOfO3"]
    assert dw.target_dw12(_read("def f(q):\n    return q.by.contains_element(1)\n"))


def test_a_read_of_a_stored_part_of_the_group_is_outside_the_verbs():
    """A group is asked, never opened (build rule 20): each stored part, ``component``, ``finite`` and ``lattice``, read
    through ``.by`` directly and through an alias, is one read outside the verbs; the control of a part reddens if that
    part is admitted to the verb list."""
    assert dw.BY_PARTS == {"component", "finite", "lattice"} and not dw.BY_PARTS & dw.BY_VERBS
    for part in sorted(dw.BY_PARTS):
        for source in (f"def f(q):\n    return q.by.{part}\n", f"def f(self):\n    g = self.by\n    return g.{part}.axes\n"):
            reading = _read(source)
            assert not dw.target_dw12(reading), source
            assert [m.number for m in reading.members if m.kind == "outside the verbs"] == [1], source


def test_a_stored_part_loaded_through_any_receiver_is_found_outside_the_group_module():
    """A group is asked, never opened, whatever names it: each stored part loaded off a parameter, a local or a chain is
    one load outside the group's module, and the same source in ``orpheus/geometry/symmetry.py`` is none.  The scan of
    ``.by`` alone read 0 of the 4 such loads in ``orpheus/geometry/spatial_group.py`` (``group.component.rotation``,
    ``group.finite`` twice, ``group.lattice.axes.axes``) on the tree before this test."""
    sources = {
        "component": "def f(group: Realization):\n    return group.component.rotation\n",
        "finite": "def f(group):\n    g = group\n    return isinstance(g.finite, NamedPointGroup)\n",
        "lattice": "def f(section):\n    return section.group.lattice.axes.axes\n",
    }
    assert set(sources) == dw.BY_PARTS
    for part, source in sources.items():
        reading = _read(source, "orpheus/geometry/spatial_group.py")
        assert not dw.target_dw12(reading), source
        assert [(m.qualname, m.number) for m in reading.members if m.kind == "stored part"] == [(part, 2 + (part == "finite"))], source
        inside = _read(source, dw.GROUP_MODULE)
        assert dw.target_dw12(inside) and not [m for m in inside.members if m.kind == "stored part"], source
    assert dw.target_dw12(_read("def f(group):\n    return group.rotation_subgroup\n", "orpheus/geometry/spatial_group.py"))


@pytest.mark.rests_on(
    "tests/gates/cross_method/test_group_head_reads.py::test_the_scan_finds_each_shape_of_read_in_a_planted_source",
    "tests/gates/cross_method/test_group_head_reads.py::test_the_scan_finds_a_read_outside_the_verbs_and_a_file_naming_the_old_head",
    "tests/gates/cross_method/test_group_head_reads.py::test_a_read_of_a_stored_part_of_the_group_is_outside_the_verbs",
    "tests/gates/cross_method/test_group_head_reads.py::test_a_stored_part_loaded_through_any_receiver_is_found_outside_the_group_module",
)
def test_no_production_module_names_the_old_head_and_every_read_calls_a_verb():
    reading = dw.scan_dw12(dw.load_tree(REPO_ROOT))
    reads = sum(m.number for m in reading.members if m.kind == "read")
    assert reads > 0, "the scan found no read of .by at all: a zero below would mean nothing"
    tree = dw.load_tree(REPO_ROOT)
    assert len(dw.stored_part_loads("orpheus/geometry/_control.py", tree[dw.GROUP_MODULE].syntax)) > 0, (
        "the stored-part scan reads no load in the module that defines the parts: a zero below would mean nothing")
    offenders = [str(m) for m in reading.members if m.kind in ("outside the verbs", "stored part", "SubgroupOfO3")]
    assert dw.target_dw12(reading), offenders
