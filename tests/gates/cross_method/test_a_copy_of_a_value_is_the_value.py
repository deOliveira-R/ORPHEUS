r"""A copy of a content-identity value is the value (ruling W33 of unit N06).

``ContentIdentity.__copy__`` and ``__deepcopy__`` return ``self``. The claim that makes this right, "every content-identity value is
immutable", is enforced here and not stated: after importing every ``orpheus`` module, every concrete subclass of ``ContentIdentity`` (found
by walking ``__subclasses__`` recursively) is a frozen dataclass, and every abstract one is abstract (``inspect.isabstract``). Its first red
was ``DualMetric`` (a plain class whose ``primal`` could be reassigned), made a frozen dataclass in the same commit.

Rows:
(i) the immutability census above, ``k of N`` in the message;
(ii) ``copy.copy`` and ``copy.deepcopy`` of a content-identity value are the value (``is``), on one axis, one face spec, one restriction and
     one dual metric. A frame (``GalerkinFrame``) and a space (``TensorSpace``) are frozen values whose identity is their content key, but they
     are not ``ContentIdentity`` classes, so their deep copy is another object EQUAL to them (a space by ``==``, a frame by the space it mints, since a frame's
     dataclass equality compares arrays elementwise); the row asserts that. The witnesses of the repaired defect (rebuilding a cyclic graph re-ran an axis's constructor on a
     half-built frame) are the 16 rows of row (iv), which deep-copy a trace after a solve;
(iii) a FIELD is not a value: its ``deepcopy`` has an EQUAL space (``==``, not ``is``: the space is not a ``ContentIdentity`` class) and owns
      its array (no shared memory), and its space's axes are the field's own axes (``is``: those are values);
(iv) the mutation "delete ``__deepcopy__``" reddens row (ii) (the deep copy of a value is then another object) and the 16 rows of
     ``tests/gates/sn/solve/test_eigenvalue_finalize_reconstruction.py`` that deep-copy a returned trace after a solve.
Exact on any host (object identity and class flags).
"""

from __future__ import annotations

import copy
import dataclasses
import importlib
import inspect
import pkgutil

import numpy as np
import pytest
from orpheus.geometry.face import Face

pytestmark = [pytest.mark.foundation]


def _content_identity_classes() -> list[type]:
    import orpheus
    from orpheus.values.content import ContentIdentity

    for module in pkgutil.walk_packages(orpheus.__path__, "orpheus."):
        if ".derivations" in module.name or module.name.endswith("plotting"):
            continue
        importlib.import_module(module.name)

    def walk(cls: type):
        for sub in cls.__subclasses__():
            yield sub
            yield from walk(sub)

    return sorted(set(walk(ContentIdentity)), key=lambda c: f"{c.__module__}.{c.__qualname__}")


def _is_frozen_dataclass(cls: type) -> bool:
    params = getattr(cls, "__dataclass_params__", None)
    return dataclasses.is_dataclass(cls) and params is not None and bool(params.frozen)


def _refuses_assignment_by_slots(cls: type) -> bool:
    """A non-dataclass value (``FrozenMapping``) that declares its slots and refuses ``__setattr__``."""
    return "__slots__" in vars(cls) and cls.__setattr__ is not object.__setattr__


def test_every_concrete_content_identity_class_is_frozen() -> None:
    classes = _content_identity_classes()
    if len(classes) < 50:
        pytest.fail(f"the walk found {len(classes)} content-identity classes, too few: it is blind")
    abstract = [c for c in classes if inspect.isabstract(c)]
    concrete = [c for c in classes if not inspect.isabstract(c)]
    mutable = [f"{c.__module__}.{c.__qualname__}" for c in concrete if not (_is_frozen_dataclass(c) or _refuses_assignment_by_slots(c))]
    if mutable:
        pytest.fail(f"{len(concrete) - len(mutable)} of {len(concrete)} concrete content-identity classes are frozen ({len(abstract)} abstract); mutable: {mutable}")


def _values() -> dict[str, object]:
    from orpheus.numerics.frame_faces import angular_frame
    from orpheus.numerics.quadrature import Quadrature
    from orpheus.numerics.metric import DiagonalMetric
    from tests.gates.cross_method.w1 import _fixtures as fx

    problem, _ = fx.sn_problem("slab", 2)
    q = Quadrature.gauss_legendre(n_ordinates=4)
    summand = problem.angular_trace.summand(Face(0, -1))
    return {
        "frame": angular_frame(q, 1),
        "axis": summand.axis("angular"),
        "face spec": problem.faces[0],
        "restriction": problem.method_space.kept(Face(0, -1), "inflow"),
        "space": summand,
        "dual metric": DiagonalMetric(np.array([1.0, 2.0, 4.0])).dual(),
    }


@pytest.mark.parametrize("which", ["axis", "face spec", "restriction", "dual metric"])
def test_a_copy_and_a_deep_copy_of_a_value_are_the_value(which: str) -> None:
    value = _values()[which]
    if copy.copy(value) is not value or copy.deepcopy(value) is not value:
        pytest.fail(f"a copy of the {which} {type(value).__name__} is another object")


@pytest.mark.parametrize("which", ["frame", "space"])
def test_a_deep_copy_of_a_frame_or_a_space_is_an_equal_object(which: str) -> None:
    from orpheus.numerics.frame_faces import measure_space

    value = _values()[which]
    if which == "frame":
        measure_space(value)
    twin = copy.deepcopy(value)
    # A frame's dataclass equality compares its array fields elementwise, so the frame is compared through the space it mints.
    same = measure_space(twin) == measure_space(value) if which == "frame" else twin == value
    if type(twin) is not type(value) or not same:
        pytest.fail(f"the deep copy of the {which} {type(value).__name__} is not equal to it")


def test_a_deep_copy_of_a_field_shares_its_space_and_owns_its_array() -> None:
    from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux
    from tests.gates.cross_method.w1 import _fixtures as fx

    problem, _ = fx.sn_problem("sphere", 2)
    field = AngularBoundaryFlux(values=np.arange(problem.angular_trace.n_coordinates, dtype=float), space=problem.angular_trace)
    twin = copy.deepcopy(field)
    if twin.space != field.space or any(a is not b for a, b in zip(twin.space.summand(Face(0, +1)).axes, field.space.summand(Face(0, +1)).axes)):
        pytest.fail("the deep copy of a field does not have an equal space over the same axes")
    if np.shares_memory(twin.values, field.values) or not np.array_equal(twin.values, field.values):
        pytest.fail("the deep copy of a field does not own an equal copy of its array")
