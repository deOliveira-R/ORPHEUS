r"""N12 (#794), G14: every ``if __debug__:`` block of ``orpheus/`` has a witness, a test that raises its message.

``python -O`` strips the block, so a test that reads it must run in a plain child or in process under the plain interpreter; the canonical run reads none of them in process, the plain CI job (``gates-plain``) reads the rest.
The census is an ``ast`` pass over every file of ``orpheus/`` (411 at the opening) that finds each ``if __debug__:`` statement; a literal table maps each block, by file and ordinal within the file, to the fragment of its message and
to the test file that carries that fragment (the shortest distinctive one, so a reworded message reds both). The four family blocks of ``_bases.py`` (ordinals 1 to 4) refuse through the one helper ``FaceField._require_door``, which says "requires" once, so their block fragment is the description they pass and the witness carries the whole message. The table is complete (0 unmapped blocks, 0 stale rows) and each row is checked against the block (the fragment is in
a string constant of the block's own ``raise``) and against the witness (the file exists and its text carries the fragment).

At the opening the census reads 10 blocks in 6 files; ``SNMethodSpace.__post_init__`` (``sn/mesh/method_space.py``) retires with the unit (its three claims are true by construction), leaving 9 in 5 files, and the one block with
no witness was ``CoupledField``'s, whose witness is ``tests/gates/cross_method/w1/test_coupled_field_labels_door.py``. The face's one misuse
check (``require_face``) adds three blocks, in the face record, the pairing and the section's normal, read by
``tests/gates/cross_method/w1/test_face_door.py``: 12 blocks in 7 files; W2a's unit A3 amend 2 adds the parse of ``LabelIdentification`` (a bare string, an empty label set), one block in `numerics/identification.py`: 13 blocks in 8 files.

Mutation: a planted 10th block in a copy of a module (``test_a_planted_block_is_found``): the census finds it, named.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[4]
ORPHEUS = ROOT / "orpheus"

#: (file under orpheus/, ordinal of the block in the file) -> (fragment of the block's message, witness test file, fragment the witness carries)
TABLE: dict[tuple[str, int], tuple[str, str, str]] = {
    ("numerics/coupled_system.py", 0): ("summand_labels must be a tuple with one distinct label per system", "tests/gates/cross_method/w1/test_coupled_field_labels_door.py", "summand_labels must be a tuple with one distinct label per system"),
    ("numerics/identification.py", 0): ("the label set is empty", "tests/gates/numerics/test_one_adjoint.py", "label set is empty"),
    ("numerics/metric.py", 0): ("a kept eigenvalue is not positive", "tests/gates/numerics/w1/test_n04_review_repairs.py", "kept eigenvalue is not positive"),
    ("numerics/spaces/radial_characteristic_space.py", 0): ("address the legs", "tests/gates/cross_method/w1/test_radial_levels_routes.py", 'refused: " + type(error).__name__'),
    ("geometry/deck.py", 0): ("FacePairing", "tests/gates/cross_method/w1/test_face_door.py", "FacePairing: 'xmax' is not a Face"),
    ("geometry/spatial_group.py", 0): ("Section.normal", "tests/gates/cross_method/w1/test_face_door.py", "Section.normal: 'xmax' is not a Face"),
    ("numerics/trace.py", 0): ("FaceSpec", "tests/gates/cross_method/w1/test_face_door.py", "FaceSpec: 'xmax' is not a Face"),
    ("numerics/trace.py", 1): ("every face-cell measure must be positive", "tests/gates/transport/fields/test_scalar_boundary_flux.py", "every face-cell measure must be positive"),
    ("transport/fields/_bases.py", 0): ("requires a face space that is a direct sum", "tests/gates/cross_method/w1/test_family_doors.py", "requires a face space that is a direct sum"),
    ("transport/fields/_bases.py", 1): ("the angular boundary trace", "tests/gates/cross_method/w1/test_family_doors.py", "requires the angular boundary trace"),
    ("transport/fields/_bases.py", 2): ("the hemispheric trace", "tests/gates/cross_method/w1/test_family_doors.py", "requires the hemispheric trace"),
    ("transport/fields/_bases.py", 3): ("the radial interior sum", "tests/gates/cross_method/w1/test_family_doors.py", "requires the radial interior sum"),
    ("transport/fields/_bases.py", 4): ("the radial boundary sum", "tests/gates/cross_method/w1/test_family_doors.py", "requires the radial boundary sum"),
}


def _blocks(tree: ast.Module) -> list[ast.If]:
    found = [n for n in ast.walk(tree) if isinstance(n, ast.If) and isinstance(n.test, ast.Name) and n.test.id == "__debug__"]
    return sorted(found, key=lambda n: n.lineno)


def _strings(node: ast.AST) -> list[str]:
    return [c.value for c in ast.walk(node) if isinstance(c, ast.Constant) and isinstance(c.value, str)]


def census(sources: dict[str, str]) -> dict[tuple[str, int], list[str]]:
    """``{(file, ordinal): the string constants of the block}`` over ``sources`` (file name to text)."""
    out: dict[tuple[str, int], list[str]] = {}
    for name, text in sources.items():
        for ordinal, block in enumerate(_blocks(ast.parse(text))):
            out[(name, ordinal)] = _strings(block)
    return out


def _orpheus_sources() -> dict[str, str]:
    return {str(p.relative_to(ORPHEUS)): p.read_text() for p in sorted(ORPHEUS.rglob("*.py"))}


def test_every_debug_block_has_a_witness() -> None:
    """G14. The ``ast`` pass finds exactly the blocks of the table (12: 0 unmapped, 0 stale); each block's message carries its fragment; each witness file exists and carries its fragment."""
    sources = _orpheus_sources()
    found = census(sources)
    problems: list[str] = []
    if len(sources) < 400:
        problems.append(f"the pass read {len(sources)} files, expected the 411 of orpheus/ (the census is vacuous)")
    unmapped = sorted(set(found) - set(TABLE))
    stale = sorted(set(TABLE) - set(found))
    if unmapped:
        problems.append(f"{len(unmapped)} of {len(found)} blocks have no witness: {unmapped}")
    if stale:
        problems.append(f"{len(stale)} rows of the table name no block: {stale}")
    for key, (block_fragment, witness, witness_fragment) in TABLE.items():
        if key in found and not any(block_fragment in s for s in found[key]):
            problems.append(f"{key}: the block's message does not carry {block_fragment!r}")
        path = ROOT / witness
        if not path.exists():
            problems.append(f"{key}: the witness {witness} does not exist")
        elif witness_fragment not in path.read_text():
            problems.append(f"{key}: the witness {witness} does not carry {witness_fragment!r}")
    if len(TABLE) != 13:
        problems.append(f"the table holds {len(TABLE)} rows, expected 13")
    if problems:
        pytest.fail("\n".join(problems))


def test_a_planted_block_is_found() -> None:
    """The positive control of the census (X1): a copy of one module with a planted second block reads one more, at the ordinal after the real one, and a module with none reads none."""
    real = (ORPHEUS / "numerics" / "trace.py").read_text()
    planted = real + "\n\ndef _planted():\n    if __debug__:\n        raise ValueError('planted block')\n"
    before, after = census({"trace.py": real}), census({"trace.py": planted})
    if len(after) != len(before) + 1:
        pytest.fail(f"the planted block was not found: {len(before)} blocks before, {len(after)} after")
    if ("trace.py", len(before)) not in after or "planted block" not in after[("trace.py", len(before))]:
        pytest.fail(f"the planted block is not at the ordinal after the real ones: {sorted(after)}")
    if census({"empty.py": "x = 1" + chr(10)}) != {}:
        pytest.fail("a module with no block reads a block")
