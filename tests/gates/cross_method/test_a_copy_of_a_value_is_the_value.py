r"""A copy of a content-identity value is the value (ruling W33 of unit N06).

``ContentIdentity.__copy__`` and ``__deepcopy__`` return ``self``. The claim that makes this right, "every content-identity value is
immutable", is enforced here and not stated: after importing every ``orpheus`` module, every concrete subclass of ``ContentIdentity`` (found
by walking ``__subclasses__`` recursively) is a frozen dataclass, and every abstract one is abstract (``inspect.isabstract``). Its first red
was ``DualMetric`` (a plain class whose ``primal`` could be reassigned), made a frozen dataclass in the same commit.

Rows:
(i) the immutability census above, ``k of N`` in the message;
(ii) ``copy.copy`` and ``copy.deepcopy`` of a content-identity value are the value (``is``), on one dual metric. The mutation "delete
     ``__deepcopy__``" reddens this row: the deep copy of a value is then another object.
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


def test_a_copy_and_a_deep_copy_of_a_dual_metric_are_the_value() -> None:
    from orpheus.numerics.metric import DiagonalMetric

    value = DiagonalMetric(np.array([1.0, 2.0, 4.0])).dual()
    if copy.copy(value) is not value or copy.deepcopy(value) is not value:
        pytest.fail(f"a copy of the dual metric {type(value).__name__} is another object")
