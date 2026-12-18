r"""G06m: the four field-family doors are content checks under ``__debug__`` (N06, spec 7.7 row G06m; D5).

Rows: the refusal runs in a subprocess WITHOUT ``-O`` (the pattern of ``tests/gates/cross_method/w1/test_radial_levels_routes.py``, whose child process drops the flag, so the row runs in the canonical ``-O`` run and in CI), with
the child importing the worktree (its ``orpheus.__file__`` is asserted); its control row runs the same code under ``-O`` and sees the direct sums of plain spaces and the other family's right space accepted on every family (8 of 8), a bare space accepted with an unreadable layout (5 of 5); each door carries the tag
``SCOPE-BOUNDARY[guard]`` with a ``machinery:`` line (``ast`` over the docstrings); no narrowing ``assert`` is left in ``radial_characteristic.py`` (``ast``). First red on the base: the four doors raise
unconditionally (the control row, which wants them accepted under ``-O``, reddens), the doors carry no tag, and the asserts exist (``[M]`` 4 doors, 3 asserts).
The subprocess rows build each family on three wrong spaces: a direct sum of two plain tensor spaces, a bare tensor space and the right space of ANOTHER family (13 constructions with the door-less field), and each refusal pins its own family's sentence. Every face field also has a floor (``FaceField.__post_init__``): its space is a direct sum, the one space that carries a layout, a raw-constructor misuse check under ``__debug__`` with ``SCOPE-BOUNDARY[guard]`` like the four doors (W50).
It cannot fire through a family (the family door refuses first), so its witness is a face field with no door of its own (``floor/bare``); under ``-O`` a bare space constructs and its layout is unreadable.
The value row (the specification's first row) asserts each family's content predicate (``is_angular_trace``, ``is_hemispheric_trace``, ``is_radial_interior``, ``is_radial_boundary``) on the right space of its family (the positive
control) and on a bare tensor space, a direct sum of plain spaces and the three other families' spaces; it runs under ``-O``, where the doors do not.
Mutation (value row only: an in-process patch does not reach the child process of the subprocess rows): weaken the angular predicate to "every summand has a factor ``angular``", or the radial interior predicate to "is a direct sum", and require the value row to red.
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
from pathlib import Path

import pytest
from orpheus.geometry.face import Face

pytestmark = [pytest.mark.foundation]

_ROOT = Path(__file__).resolve().parents[4]
ROOT = _ROOT / "orpheus"

CODE = """
import numpy as np, orpheus
print("file " + orpheus.__file__)
from orpheus.data.macro_xs.synthetic import get_mixture
from orpheus.geometry import StructuredGeometry
from orpheus.geometry.deck import MirrorDeck
from orpheus.mesh import CellsByCount, Mesher
from orpheus.numerics.axis import EnergyAxis
from orpheus.numerics.factor import Factor, Kind, Variance
from orpheus.numerics.axis import VarianceChart
from orpheus.numerics.quadrature import Quadrature
from orpheus.numerics.space import TensorSpace
from orpheus.numerics.spaces.radial_characteristic_space import radial_boundary_space, radial_interior_space
from orpheus.numerics.direct_sum import DirectSumSpace
from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
from orpheus.transport.fields.scalar_boundary_flux import ScalarBoundaryFlux
from orpheus.transport.fields.radial_characteristic_boundary_flux import RadialCharacteristicBoundaryFlux
from orpheus.transport.fields.radial_characteristic_interior_flux import RadialCharacteristicInteriorFlux
from orpheus.transport.mesh.material_mesh import MaterialMesh
from orpheus.transport.phase_spaces import angular_trace_space, scalar_trace_space
from orpheus.transport.spatial import DiamondDifference
mesh = MaterialMesh(Mesher(StructuredGeometry.from_homogeneous(10.0, MirrorDeck())).partition(CellsByCount.uniform_width(4)).mesh, {0: get_mixture("A", "2g")})
energy = Factor.whole_on(EnergyAxis.synthetic(2), Kind.MEASURE, VarianceChart.DENSITY)
volumes = np.array([1.5, 2.5, 3.5, 4.5])
right = {
    "angular": angular_trace_space(mesh, Quadrature.gauss_legendre(4), DiamondDifference()),
    "scalar": scalar_trace_space(mesh),
    "radial_boundary": radial_boundary_space((0, 1), energy, 4, volumes),
    "radial_interior": radial_interior_space((0, 1), energy, 4, volumes),
}
#: the right space of ANOTHER family, one per family (the angular door meets the hemispheric trace, the radial boundary door the radial interior sum, and back)
other = {"angular": "scalar", "scalar": "angular", "radial_boundary": "radial_interior", "radial_interior": "radial_boundary"}
bare = TensorSpace.declared("plain", (8,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
half = TensorSpace.declared("plain", (4,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
families = {"angular": AngularBoundaryFlux, "scalar": ScalarBoundaryFlux, "radial_boundary": RadialCharacteristicBoundaryFlux, "radial_interior": RadialCharacteristicInteriorFlux}


def read(label, family, space):
    try:
        field = family(values=np.zeros(space.shape), space=space)
        try:
            field.layout
            print(label + " accepted")
        except AttributeError:
            print(label + " accepted layout-unreadable")
    except (TypeError, ValueError) as error:
        print(label + " refused: " + str(error)[:160].replace(chr(10), " "))
    except Exception as error:
        print(label + " accepted-then-failed: " + type(error).__name__)

for name, family in families.items():
    for kind, space in {"sum": DirectSumSpace.of_pairs((("a", half), ("b", half))), "bare": bare, "other": right[other[name]]}.items():
        read(name + "/" + kind, family, space)

#: a face field with NO family door of its own: the floor of ``FaceField.__post_init__`` alone
from dataclasses import dataclass
from orpheus.transport.fields._bases import FaceField
@dataclass(frozen=True, eq=False, kw_only=True, repr=False)
class DoorlessFaceField(FaceField[str]):
    @classmethod
    def _face_space_of(cls, mesh):
        raise NotImplementedError
read("floor/bare", DoorlessFaceField, bare)
"""


def _run(*flags: str) -> list[str]:
    env = {k: v for k, v in os.environ.items() if k != "PYTHONOPTIMIZE"}
    env["PYTHONPATH"] = os.pathsep.join([str(_ROOT), *([env["PYTHONPATH"]] if env.get("PYTHONPATH") else [])])
    r = subprocess.run([sys.executable, *flags, "-c", CODE], env=env, cwd=_ROOT, capture_output=True, text=True, timeout=180)
    if r.returncode != 0:
        pytest.fail(f"the subprocess ({flags}) exited {r.returncode}: {r.stderr[-400:]}")
    lines = r.stdout.strip().splitlines()
    if not lines or Path(lines[0].split(" ", 1)[1]).resolve() != (ROOT / "__init__.py").resolve():
        pytest.fail(f"the child did not import the worktree: {lines[:1]}")
    return lines[1:]


FAMILIES = ("angular", "scalar", "radial_boundary", "radial_interior")
KINDS = ("sum", "bare", "other")
FLOOR = "floor/bare"

#: The shortest distinctive fragment of each door's own sentence (``AngularBoundaryField``, ``ScalarBoundaryField``, ... ``__post_init__``): a door that refuses on ANOTHER family's predicate says another family's sentence.
FRAGMENTS = {
    "angular": "requires the angular boundary trace",
    "scalar": "requires the hemispheric trace",
    "radial_boundary": "requires the radial boundary sum",
    "radial_interior": "requires the radial interior sum",
}


def test_each_door_refuses_a_wrong_space_with_its_own_sentence_when_debug_is_on() -> None:
    r"""Each family's door refuses three wrong spaces (a direct sum of plain spaces, a bare space, and the right space of ANOTHER family) without ``-O``, each with ITS OWN family's sentence:
    a door bound to another family's predicate refuses with that other sentence and reddens the row (a door that tested the hemispheric predicate on the angular field read all 12 refusals
    correct by their prefix alone, qa-A A3)."""
    got = dict(line.split(" ", 1) for line in _run())
    bad = {k: v for k, v in got.items() if not v.startswith("refused")}
    wrong_sentence = {k: v for k, v in got.items() if k != FLOOR and v.startswith("refused") and FRAGMENTS[k.split("/")[0]] not in v}
    floor = got.get(FLOOR, "")
    if set(got) != {f"{name}/{kind}" for name in FAMILIES for kind in KINDS} | {FLOOR} or bad or wrong_sentence or "requires a face space that is a direct sum" not in floor:
        pytest.fail(f"doors that did not refuse without -O: {bad}; refused with another sentence: {wrong_sentence}; the floor read {floor!r}; read {sorted(got)}")


def test_the_control_sees_the_wrong_spaces_accepted_under_O() -> None:
    got = dict(line.split(" ", 1) for line in _run("-O"))
    refused = {k: v for k, v in got.items() if k.endswith(("/sum", "/other")) and v.startswith("refused")}
    accepted = {k for k, v in got.items() if k.endswith(("/sum", "/other")) and v == "accepted"}
    if len(got) != 13 or refused or accepted != {f"{name}/{kind}" for name in FAMILIES for kind in ("sum", "other")}:
        pytest.fail(f"under -O the doors still refuse (they must be __debug__ checks): {refused}; accepted {sorted(accepted)}")


def test_under_O_a_bare_space_is_accepted_and_its_layout_is_unreadable() -> None:
    r"""The floor is a ``__debug__`` check too (W50, ``SCOPE-BOUNDARY[guard]``): under ``-O`` a bare space constructs on every family and on a field with no door, and the first read of
    the layout raises ``AttributeError`` (the type refuses it statically, ``space: DirectSumSpace``). The three checks that followed the layout read (the buffer against the layout, the space
    against the layout) are deleted: each is an invariant of ``DirectSumSpace`` (its shape is ``(layout.total_size,)`` by construction) that ``Field``'s buffer-against-space comparison
    then implies, and a mutation of either read 0 reds in 1471 tests."""
    got = dict(line.split(" ", 1) for line in _run("-O"))
    bare = {k for k, v in got.items() if k.endswith("/bare") and v == "accepted layout-unreadable"}
    if bare != {f"{name}/bare" for name in FAMILIES} | {FLOOR}:
        pytest.fail(f"under -O the bare-space constructions read {sorted(bare)} as accepted with an unreadable layout; read {got}")


def test_each_door_carries_the_scope_boundary_tag_and_the_narrowing_asserts_are_gone() -> None:
    bases = (ROOT / "transport/fields/_bases.py").read_text()
    tree = ast.parse(bases)
    tagged = 0
    for cls in (n for n in ast.walk(tree) if isinstance(n, ast.ClassDef) and n.name in {"AngularBoundaryField", "ScalarBoundaryField", "RadialCharacteristicInteriorField", "RadialCharacteristicBoundaryField"}):
        doc = ast.get_docstring(cls) or ""
        post = next((n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "__post_init__"), None)
        post_doc = (ast.get_docstring(post) or "") if post else ""
        text = doc + post_doc + "\n".join(bases.splitlines()[cls.lineno - 1 : cls.end_lineno])
        if "SCOPE-BOUNDARY[guard]" in text and "machinery:" in text:
            tagged += 1
    if tagged != 4:
        pytest.fail(f"{tagged} of 4 family doors carry SCOPE-BOUNDARY[guard] with a machinery: line")
    asserts = [n.lineno for n in ast.walk(ast.parse((ROOT / "sn/operators/radial_characteristic.py").read_text())) if isinstance(n, ast.Assert)]
    if asserts:
        pytest.fail(f"radial_characteristic.py holds {len(asserts)} bare asserts at lines {asserts}")


def _family_spaces() -> dict[str, object]:
    r"""One right space per family (the angular and scalar traces of a slab, the radial interior and boundary sums over two levels) and two wrong ones."""
    import numpy as np

    from orpheus.data.macro_xs.synthetic import get_mixture
    from orpheus.geometry import StructuredGeometry
    from orpheus.geometry.deck import MirrorDeck
    from orpheus.mesh import CellsByCount, Mesher
    from orpheus.numerics.axis import EnergyAxis
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.factor import Factor, Kind, Variance
    from orpheus.numerics.axis import VarianceChart
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.space import TensorSpace
    from orpheus.numerics.spaces.radial_characteristic_space import radial_boundary_space, radial_interior_space
    from orpheus.transport.mesh.material_mesh import MaterialMesh
    from orpheus.transport.phase_spaces import angular_bulk_space, angular_trace_space, scalar_trace_space
    from orpheus.transport.spatial import DiamondDifference

    mesh = MaterialMesh(Mesher(StructuredGeometry.from_homogeneous(10.0, MirrorDeck())).partition(CellsByCount.uniform_width(4)).mesh, {0: get_mixture("A", "2g")})
    energy = Factor.whole_on(EnergyAxis.synthetic(2), Kind.MEASURE, VarianceChart.DENSITY)
    volumes = np.array([1.5, 2.5, 3.5, 4.5])
    plain = TensorSpace.declared("plain", (4,), Variance(Kind.FUNCTION, VarianceChart.DENSITY))
    return {
        "angular": angular_trace_space(mesh, Quadrature.gauss_legendre(4), DiamondDifference()),
        "scalar": scalar_trace_space(mesh),
        "radial_interior": radial_interior_space((0, 1), energy, 4, volumes),
        "radial_boundary": radial_boundary_space((0, 1), energy, 4, volumes),
        "plain": plain,
        "sum of bulk angular": DirectSumSpace.of_pairs(((Face(0, -1), angular_bulk_space(mesh, Quadrature.gauss_legendre(4))),)),
        "sum of plain": DirectSumSpace.of_pairs((("a", plain), ("b", plain))),
    }


def test_each_family_predicate_is_true_of_its_own_space_only() -> None:
    r"""The value of the four content predicates on the seven spaces: the diagonal is True and every other cell False (it runs under ``-O``, where the doors do not)."""
    from orpheus.numerics.trace import is_angular_trace, is_hemispheric_trace, is_radial_boundary, is_radial_interior

    predicates = {"angular": is_angular_trace, "scalar": is_hemispheric_trace, "radial_interior": is_radial_interior, "radial_boundary": is_radial_boundary}
    spaces = _family_spaces()
    read = {(p, s): predicates[p](spaces[s]) for p in predicates for s in spaces}
    expected = {(p, s): p == s for p in predicates for s in spaces}
    # N12 C4 (spec 6.12-c section 7, D1): the door asks for the family's content under a face key, not for the face form. The frame of a face is
    # that content too: a face leg's spatial measure lives on an orbit space whose section reads the key's normal, and the bulk angular space lives
    # on the bare line, so a bulk-weighted sum keyed by a face is no face leg and the angular door refuses it (it admitted it while the normal was
    # read from the key alone).
    wrong = {k: (read[k], expected[k]) for k in read if read[k] != expected[k]}
    if wrong or len(read) != 28:
        pytest.fail(f"{len(wrong)} of {len(read)} predicate readings differ from the expectation (read, expected): {wrong}")
