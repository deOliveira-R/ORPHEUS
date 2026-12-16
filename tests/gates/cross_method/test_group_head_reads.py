r"""DW12 on the real tree: no production module names ``SubgroupOfO3``, and every read of a quotient's group calls a verb of the group head.

The reading is the done-when script's own predicate (``scan_dw12`` and ``target_dw12`` of
``tools/ontology/w6_donewhen.py``), not a census of this file's. A read is a load of ``.by``, each use of a name bound
from it as the receiver of an attribute, and a ``match`` class pattern with the keyword ``by``; a read is outside the
verbs when the attribute it calls is not one of the group head's verbs; the third member is a file that names
``SubgroupOfO3``. The target is 0 outside the verbs and 0 files.

An instrument reads otherwise only if some realizable state changes its reading (X1), so the planted controls come
first: a ``match`` pattern with ``by=b`` and an alias ``by = self.entry.by`` followed by ``by.mirror_axis`` are each
one read; a read of an attribute that is no verb is one outside the verbs; a source that annotates a field with
``SubgroupOfO3`` is one file. The real-tree test then asserts the reads are not zero (a scan that finds no read
reads the same zero as a clean tree).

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


@pytest.mark.rests_on(
    "tests/gates/cross_method/test_group_head_reads.py::test_the_scan_finds_each_shape_of_read_in_a_planted_source",
    "tests/gates/cross_method/test_group_head_reads.py::test_the_scan_finds_a_read_outside_the_verbs_and_a_file_naming_the_old_head",
    "tests/gates/cross_method/test_group_head_reads.py::test_a_read_of_a_stored_part_of_the_group_is_outside_the_verbs",
)
def test_no_production_module_names_the_old_head_and_every_read_calls_a_verb():
    reading = dw.scan_dw12(dw.load_tree(REPO_ROOT))
    reads = sum(m.number for m in reading.members if m.kind == "read")
    assert reads > 0, "the scan found no read of .by at all: a zero below would mean nothing"
    offenders = [str(m) for m in reading.members if m.kind in ("outside the verbs", "SubgroupOfO3")]
    assert dw.target_dw12(reading), offenders
