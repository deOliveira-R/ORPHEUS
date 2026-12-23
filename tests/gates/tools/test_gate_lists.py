r"""N12 (#794), G13 (O794-U2): the four gate lists are written once and the plain job runs them.

``.github/workflows/gates.yml`` lists the gate files of four steps (the generator, the Gauss rules, the content digests, the W1 space algebra) literally. The lists move to four files, ``tools/ci/gate_lists/{generators,gauss,
digests,space_algebra}.txt``, one path per line, and both jobs read them: the job ``gates`` runs them under ``-O`` and the job ``gates-plain`` runs the same lists under the plain interpreter (every ``if __debug__:`` check
running), adding ``tests/gates/transport/fields/test_scalar_boundary_flux.py`` (the sole in-process witness of ``trace.py``'s positive-measure check) and deselecting by node id the one ``-O``-only test.

Arithmetic of the population. At the opening the four literal lists hold 13 + 3 + 7 + 120 = 143 paths. Unit N12's gates phase adds its 12 new gate files to the W1 step by name, so the lists written at the build hold
143 + 12 = 155 distinct paths: the 12 are ``test_axis_index_set.py``, ``test_axis_identity_parts.py``, ``test_levels_are_derived.py``, ``test_debug_blocks_have_witnesses.py`` (``tests/gates/numerics/w1/``),
``test_one_door_law.py``, ``test_axis_quadrature_objects.py``, ``test_axis_bytes.py``, ``test_cut_of_another_face.py``, ``test_coupled_field_labels_door.py`` (``tests/gates/cross_method/w1/``),
``test_closure_refuses_a_counting_axis.py`` (``tests/gates/sn/angular/``), ``test_method_space_door.py`` (``tests/gates/sn/mesh/``) and this file (``tests/gates/tools/``). A 13th file, the host-keyed ``tests/gates/numerics/w1/test_axis_digest_record_794.py``, is written and NOT listed, so the count stays 143 + 12.

First red at the base: the four list files do not exist and the YAML carries the paths literally (``scratch/ontology/w1/open/794/m2_p1_ci_lists.py``) and has no plain job.
Mutation (``test_the_check_reads_red_on_a_mutated_workflow``, on a synthetic workflow text): a path duplicated into the YAML reds; the plain job given ``-O`` reds.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

pytestmark = pytest.mark.foundation

ROOT = Path(__file__).resolve().parents[3]
LIST_DIR = ROOT / "tools" / "ci" / "gate_lists"
LISTS = ("generators", "gauss", "digests", "space_algebra")
SIZES = {"generators": 21, "gauss": 3, "digests": 8, "space_algebra": 172}
N_PATHS = 204  # 19 (13, test_gate_launcher.py and test_gate_compare.py of #799, test_w6_donewhen.py and test_test_layers.py of W6, test_w2_donewhen.py and test_operator_ends.py of W2a's A0) + 3 + 7 + (120 + 16 new gate files of unit N12: 12 of its gates phase, 4 of its review) + 2 of W6's U1 + 1 of its U4 + 3 of its wave B (U2, U5a, U5b) + 6 of its unit U3a + 4 of its unit U3b + 3 of its unit U6 (the orbit-space head, the line quotient, the point section) + 7 of U6's last amend (the carry gate, the quotient rows, the retired chart, the four body-form gates; each under 3 s single-process with -O) + 3 of its unit U7a (the domain, its parity with the geometry it replaces, a group moved to a point) - 1 of its unit U7b (that parity file, retired with the class it compared) + 2 of the same unit (the factories of a domain, the face areas of a 1-D mesh) + 1 of the amend of the same unit (the walk of a periodic cell admits what it samples) + 2 of its unit U11 (the one door of a face, the frame of an (r,z) face) + 0 of W2a's unit A0 (the gates of the ends instruments, test_operator_ends.py, moved out of the layered numerics directory into the generators list) + 1 of W2a's unit A1 (the gates of the stored-ends base, test_stored_ends_operator.py) + 1 of W2a's A2 (test_canonical_maps.py) + 3 of W2a's A3 (test_one_adjoint.py, test_shortcut_prediction.py, test_one_adjoint_census.py) + 1 of W2a's A5b (test_w2_adjoint_feeder.py)
DESELECT = "tests/gates/numerics/w1/test_frame_measure_sign.py::test_a_frame_refuses_an_indefinite_gram"
ADDED = "tests/gates/transport/fields/test_scalar_boundary_flux.py"
PATH = re.compile(r"tests/[\w/]+\.py")


def _jobs(text: str) -> dict[str, str]:
    """The text of each job of a workflow, by the name of its key under ``jobs:`` (two-space indent)."""
    out: dict[str, list[str]] = {}
    current = None
    in_jobs = False
    for line in text.splitlines():
        if line.startswith("jobs:"):
            in_jobs = True
            continue
        if in_jobs:
            m = re.match(r"^  ([\w-]+):\s*(#.*)?$", line)
            if m:
                current = m.group(1)
                out[current] = []
            elif current is not None:
                out[current].append(line)
    return {k: "\n".join(v) for k, v in out.items()}


def _pytest_lines(job: str) -> list[str]:
    return [line.strip() for line in job.splitlines() if "pytest" in line and "-m pytest" in line]


def read_lists(directory: Path) -> dict[str, list[str]]:
    return {name: [line.strip() for line in (directory / f"{name}.txt").read_text().splitlines() if line.strip()] for name in LISTS if (directory / f"{name}.txt").exists()}


def check(workflow: str, lists: dict[str, list[str]], root: Path) -> list[str]:
    """The problems of a workflow text and its lists (``[]`` when the four lists are written once and the plain job runs them)."""
    problems: list[str] = []
    missing = [n for n in LISTS if n not in lists]
    if missing:
        problems.append(f"the list files {missing} do not exist")
    paths = [p for n in LISTS for p in lists.get(n, [])]
    if not missing:
        if len(paths) != N_PATHS or len(set(paths)) != N_PATHS:
            problems.append(f"the lists name {len(paths)} paths ({len(set(paths))} distinct), expected {N_PATHS}")
        gone = [p for p in paths if not (root / p).exists()]
        if gone:
            problems.append(f"{len(gone)} listed paths do not exist: {gone[:3]}")
        wrong_sizes = {n: len(lists[n]) for n in LISTS if len(lists[n]) != SIZES[n]}
        if wrong_sizes:
            problems.append(f"list sizes {wrong_sizes}, expected {SIZES}")
    jobs = _jobs(workflow)
    gates, plain = jobs.get("gates", ""), jobs.get("gates-plain")
    list_lines = [line for line in _pytest_lines(gates) if "gate_lists" in line or any(p in line for p in paths)]
    literal = [line for line in _pytest_lines(gates) if PATH.search(line) and "test_pyright_ratchet" not in line]
    if literal:
        problems.append(f"{len(literal)} pytest lines of the job gates carry literal tests/ paths (only the pyright ratchet step may)")
    cats = [f"$(cat tools/ci/gate_lists/{n}.txt)" for n in LISTS]
    for cat in cats:
        if cat not in gates:
            problems.append(f"the job gates does not read {cat}")
    if plain is None:
        problems.append("there is no job gates-plain")
        return problems
    for cat in cats:
        if cat not in plain:
            problems.append(f"the job gates-plain does not read {cat}")
    if re.search(r"python\s+-O\b|\s-O\s", plain):
        problems.append("the job gates-plain runs under -O")
    if f"--deselect {DESELECT}" not in plain:
        problems.append(f"the job gates-plain does not deselect {DESELECT}")
    if ADDED not in plain:
        problems.append(f"the job gates-plain does not add {ADDED}")
    del list_lines
    return problems


def test_the_four_lists_are_written_once_and_the_plain_job_runs_them() -> None:
    """G13. The four list files exist and name ``N_PATHS`` distinct, existing paths (143 at the opening, the two gate files of #799, the 16 gate files of the unit N12, one of W6's U0 two of its U1 and one of its U4); ``gates.yml`` has 0 literal ``tests/`` paths in the pytest lines of the four list
    steps; both jobs ``cat`` the same four files; ``gates-plain`` has no ``-O``, deselects the one ``-O``-only test by node id and adds ``test_scalar_boundary_flux.py``."""
    problems = check((ROOT / ".github" / "workflows" / "gates.yml").read_text(), read_lists(LIST_DIR), ROOT)
    if problems:
        pytest.fail("\n".join(problems))


_GOOD = """jobs:
  gates:
    steps:
      - name: a
        run: .venv/bin/python -O -m pytest $(cat tools/ci/gate_lists/generators.txt) -q
      - name: b
        run: .venv/bin/python -O -m pytest $(cat tools/ci/gate_lists/gauss.txt) -q
      - name: c
        run: .venv/bin/python -O -m pytest $(cat tools/ci/gate_lists/digests.txt) -q
      - name: d
        run: .venv/bin/python -O -m pytest $(cat tools/ci/gate_lists/space_algebra.txt) -q
      - name: pyright
        run: .venv/bin/python -O -m pytest tests/gates/test_pyright_ratchet.py -q
  gates-plain:
    steps:
      - name: plain
        run: |
          .venv/bin/python -m pytest $(cat tools/ci/gate_lists/generators.txt) -q
          .venv/bin/python -m pytest $(cat tools/ci/gate_lists/gauss.txt) -q
          .venv/bin/python -m pytest $(cat tools/ci/gate_lists/digests.txt) -q
          .venv/bin/python -m pytest $(cat tools/ci/gate_lists/space_algebra.txt) tests/gates/transport/fields/test_scalar_boundary_flux.py -q --deselect tests/gates/numerics/w1/test_frame_measure_sign.py::test_a_frame_refuses_an_indefinite_gram
"""


def _synthetic_lists(tmp_path: Path) -> tuple[dict[str, list[str]], Path]:
    """Four lists of the right sizes naming existing files of a scratch root (the checker's own control population)."""
    lists: dict[str, list[str]] = {}
    k = 0
    for name in LISTS:
        lists[name] = []
        for _ in range(SIZES[name]):
            rel = f"tests/gates/synthetic_{k}.py"
            (tmp_path / "tests" / "gates").mkdir(parents=True, exist_ok=True)
            (tmp_path / rel).write_text("")
            lists[name].append(rel)
            k += 1
    return lists, tmp_path


def test_the_check_reads_red_on_a_mutated_workflow(tmp_path: Path) -> None:
    """The positive control of G13 (X1), the mutations read on a synthetic workflow: the good text reads green; a path duplicated into a list step reads red; the plain job given ``-O`` reads red."""
    lists, root = _synthetic_lists(tmp_path)
    if check(_GOOD, lists, root):
        pytest.fail(f"the synthetic good workflow reads red: {check(_GOOD, lists, root)}")
    duplicated = _GOOD.replace("generators.txt) -q\n      - name: b", "generators.txt) tests/gates/synthetic_0.py -q\n      - name: b", 1)
    if not check(duplicated, lists, root):
        pytest.fail("a path duplicated into the YAML reads green")
    with_o = _GOOD.replace(".venv/bin/python -m pytest $(cat tools/ci/gate_lists/gauss.txt)", ".venv/bin/python -O -m pytest $(cat tools/ci/gate_lists/gauss.txt)", 1)
    if not check(with_o, lists, root):
        pytest.fail("the plain job given -O reads green")
