r"""The typed face of an axis-aligned box: an axis index and an outward sign.

A face of a box in the section's coordinates is a codimension-1 cell of the box's cubical complex, and an axis-aligned
face is completely described by its OUTWARD NORMAL, :math:`\hat n_f = \mathrm{sign}\cdot\hat e_{\rm axis}`, stored
sparsely as the pair ``(axis, sign)``. :class:`Face` is that pair as a value: two integers, compared and hashed by value,
refused at construction unless the axis is one of the three named axes and the sign is :math:`\pm 1`. The faces are
ordered by the pair, the axis first and the sign second, so ``sorted`` of any faces is the order of :meth:`Face.all`
(``xmin, xmax, ymin, ymax, zmin, zmax``), and the text of a face (``str``) is its name.

The letter of :attr:`Face.name` (``"xmin"``, ``"ymax"``, ``"zmax"``) is the position of a section coordinate, never a
column of :math:`\mathbb{R}^3`: on an :math:`(r, z)` mesh the letter ``y`` names the axial coordinate, which is column 2
of :math:`\mathbb{R}^3`. The letters themselves live in :mod:`orpheus.geometry.coord`, the lower module this one
imports them from.

:meth:`Face.parse` is the one input boundary for strings and admits exactly the six Cartesian names; every other string
(including the radial words ``inner`` and ``outer`` that a mesh writes as its own labels) is refused.
"""

from __future__ import annotations

import operator
from dataclasses import dataclass
from typing import Literal

from orpheus.geometry.coord import AXIS_NAMES

__all__ = ["FACE_NAMES", "Face", "require_face"]

_SUFFIX_OF_SIGN: dict[int, str] = {-1: "min", +1: "max"}


@dataclass(frozen=True, order=True)
class Face:  # concept: face | role: head | kind: set
    r"""A face of an axis-aligned box: the axis of its outward normal and the sign of that normal.

    ``Face(1, +1)`` is ``ymax``. A face is a plain value: two integers, exact equality, no roster entry. Faces are ordered
    as the pairs ``(axis, sign)`` are, which is the order of :meth:`all`; ``str(face)`` is :attr:`name`, so a face reads
    as its name wherever it is written as text (the name of a sum labelled by faces, a message).

    Raises
    ------
    TypeError
        If ``axis`` or ``sign`` is not an integer (``operator.index`` accepts it: a numpy integer passes and is stored as an
        ``int``; a ``bool``, a float and a string do not).
    ValueError
        If ``axis`` is not in ``0 <= axis < 3`` or ``sign`` is not ``-1`` or ``+1``.
    """

    axis: int
    sign: Literal[-1, 1]

    def __post_init__(self) -> None:
        for label, value in (("axis", self.axis), ("sign", self.sign)):
            try:
                if isinstance(value, bool):
                    raise TypeError
                whole = operator.index(value)
            except TypeError:
                raise TypeError(f"Face {label} must be an int, got {value!r} of type {type(value).__name__}") from None
            object.__setattr__(self, label, whole)  # an integer-like (a numpy integer) is stored as the int it indexes
        if not 0 <= self.axis < len(AXIS_NAMES):
            raise ValueError(f"Face axis {self.axis} is outside the named-axis inventory {AXIS_NAMES}")
        if self.sign not in _SUFFIX_OF_SIGN:
            raise ValueError(f"Face sign must be +1 (the axis's max face) or -1 (its min face); got {self.sign!r}")

    @property
    def name(self) -> str:
        r"""The canonical name: the axis letter and ``min`` or ``max``, ``Face(0, -1).name == "xmin"``."""
        return f"{AXIS_NAMES[self.axis]}{_SUFFIX_OF_SIGN[self.sign]}"

    def __str__(self) -> str:
        return self.name

    @property
    def opposite(self) -> Face:
        r"""The face across the box: the same axis, the opposite outward normal."""
        return Face(self.axis, -self.sign)

    @staticmethod
    def all() -> tuple[Face, ...]:
        r"""The six faces in the order ``xmin, xmax, ymin, ymax, zmin, zmax``."""
        return tuple(Face(axis, sign) for axis in range(len(AXIS_NAMES)) for sign in (-1, +1))

    @staticmethod
    def parse(s: str) -> Face:
        r"""The face a canonical name denotes.

        Raises
        ------
        ValueError
            If ``s`` is not one of the six names ``xmin, xmax, ymin, ymax, zmin, zmax``; the message begins
            ``Unknown face name``.
        """
        face = _FACE_OF_NAME.get(s) if isinstance(s, str) else None
        if face is None:
            raise ValueError(f"Unknown face name {s!r}; valid faces are {sorted(_FACE_OF_NAME)}")
        return face


def require_face(value: object, where: str) -> Face:
    r"""``value`` if it is a :class:`Face`; otherwise the one refusal of a value that is not a face, a ``TypeError`` naming
    ``where``, the value and its type, and the door a face name enters by (:meth:`Face.parse`).

    Called unconditionally at an input boundary (the roles a caller declares, a binding) and under ``if __debug__:`` in a
    record whose field is typed ``Face`` (a misuse check, the type checker its witness).
    """
    if not isinstance(value, Face):
        raise TypeError(f"{where}: {value!r} is not a Face (a {type(value).__name__}); Face.parse reads a face name")
    return value


#: Every canonical face name, in axis-then-endpoint order, derived from :meth:`Face.all`.
FACE_NAMES: tuple[str, ...] = tuple(f.name for f in Face.all())

_FACE_OF_NAME: dict[str, Face] = {f.name: f for f in Face.all()}
