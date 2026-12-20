"""What the done-when scripts of the ontology waves share: the entry that checks the tree, the exit law, a reading and a row.

A done-when script (``w6_donewhen.py``, ``w2_donewhen.py``) is run from a directory outside the repository with the tree to read
named by ``ORPHEUS_TREE``. Its module level imports the standard library only; the three-line bootstrap in each script puts the
tree the script belongs to on the path, imports this module, and takes it off again, so that ``enter`` is the first to put
``ORPHEUS_TREE`` at ``sys.path[0]`` and the first import of ``orpheus`` is the tree check below.

The contract of a row, read from the geometry wave's (W6): a row has a ``scan`` that returns a ``Reading``, a ``target`` that says
whether the reading is where the build wants it, and a planted ``control`` whose reading must be exactly ``expected_count`` with
exactly the rendered ``expected_members`` (every arm of the predicate held by one member, so losing an arm changes the reading).
A reading is evidence only if the instrument that gave it can read otherwise.

Exit codes: 0 when every row is at its target, 1 when some row is red, 2 when a planted control is not found or the tree check fails
(``CONTROL FAILED <row>``, ``CONTROL FAILED tree``); 2 takes precedence over 1.
"""
from __future__ import annotations

import dataclasses
import os
import pathlib
import sys
from collections.abc import Callable
from typing import Any


def exit_code(lost: list[str], red: bool) -> int:
    """The exit law of the done-when scripts: 2 when a control was lost, else 1 when a row is red, else 0."""
    return 2 if lost else (1 if red else 0)


def enter(main: Callable[[pathlib.Path], int]) -> int:
    """The script entry: put ``ORPHEUS_TREE`` first on the path, check that ``orpheus`` resolves under it, run ``main(tree)``."""
    named = os.environ.get("ORPHEUS_TREE", "")
    if not named:
        print("CONTROL FAILED tree: ORPHEUS_TREE names no directory")
        return 2
    root = pathlib.Path(named).resolve()
    sys.path.insert(0, str(root))
    try:
        import orpheus
    except ImportError as error:
        print(f"CONTROL FAILED tree: orpheus does not import ({error})")
        return 2
    resolved = pathlib.Path(orpheus.__file__ or "").resolve()
    print(f"orpheus.__file__ = {resolved}")
    if root not in resolved.parents:
        print(f"CONTROL FAILED tree: {resolved} does not lie under {root}")
        return 2
    return main(root)


@dataclasses.dataclass(frozen=True)
class Reading:
    """What a scan counted: ``count`` in the row's own unit, the ``members`` it names (rendered), ``census`` a reported population that
    is not part of the count."""
    count: int
    members: tuple[str, ...] = ()
    census: tuple[tuple[str, int], ...] = ()

    def __post_init__(self) -> None:
        if isinstance(self.count, bool) or not isinstance(self.count, int) or self.count < 0:
            raise ValueError(f"a reading's count is a non-negative integer, got {self.count!r}")
        if not isinstance(self.members, tuple) or not all(isinstance(m, str) for m in self.members):
            raise ValueError(f"a reading's members are a tuple of strings, got {self.members!r}")


@dataclasses.dataclass(frozen=True)
class ControlledRow:
    """A row of a done-when script. ``scan(context)`` reads the tree, ``target(reading)`` says whether it is at the target, ``render``
    prints it; ``control()`` reads planted material and must give ``expected_count`` with ``expected_members``. ``owned`` rows are
    printed with their reading and never a target of the build list."""
    id: str
    scan: Callable[[Any], Reading]
    target: Callable[[Reading], bool]
    render: Callable[[Reading], str]
    control: Callable[[Any], Reading]
    expected_count: int
    expected_members: tuple[str, ...]
    owned: bool = False

    def __post_init__(self) -> None:
        if not isinstance(self.id, str) or not self.id:
            raise ValueError(f"a row has a non-empty string id, got {self.id!r}")
        if not all(callable(c) for c in (self.scan, self.target, self.render, self.control)):
            raise ValueError(f"row {self.id}: scan, target, render and control are callables")
        if not isinstance(self.expected_members, tuple) or not all(isinstance(m, str) for m in self.expected_members):
            raise ValueError(f"row {self.id}: expected_members are a tuple of strings, got {self.expected_members!r}")

    def control_found(self, context: Any) -> bool:
        reading = self.control(context)
        return reading.count == self.expected_count and sorted(reading.members) == sorted(self.expected_members)
