r"""The direct sum of function spaces: one type for the full field and the coupled system (concept ``space``).

A :class:`DirectSumSpace` is the biproduct :math:`V = \bigoplus_l V_l` of labelled summand spaces. Its coordinates are the summands'
coordinates concatenated in label order, and the layout that cuts the concatenation (:class:`~orpheus.numerics.coproduct_layout.CoproductLayout`)
is the one place the offsets are computed (law L13). The injection :math:`\iota_l` and the projection :math:`\pi_l` are :meth:`pack` and
:meth:`unpack` by label, and they satisfy the biproduct laws: :math:`\pi_l \iota_m = \delta_{lm}`, :math:`\sum_l \iota_l \pi_l = \mathrm{id}`, and
:math:`\langle \pi_l x, y\rangle_{V_l} = \langle x, \iota_l y\rangle_V` under the block-diagonal metric.

**Identity** is the ordered ``(label, summand key)`` pairs: two sums over isomorphic summands with different labels are unequal, and so are two
sums over the same labelled summands in two orders (the offsets differ). A nested sum is not equal to its flattening.

**The typed element.** A sum reads and rebuilds its typed element through three accesses of the carrier class and nothing else: ``blocks``, the tuple
of the summand elements in label order, ``summand_labels``, the summand labels the element is admitted by (an object without them is not a carrier of a sum), and
``with_blocks(blocks)``, the same concrete class rebuilt with those blocks. The primal sum has ONE element form per carrier: a face field is the carrier of its sum (a block of it a view of its packed buffer), a full field is
the carrier of its bulk and trace; the dual sum has one element form too, a ``Covector`` of the flat chart (the blocked covector that would make the dual a sum of covectors, and the role classes of a source or a residual, are #633, #666 and W3). The form of a block is decided by its SUMMAND (``DirectSumSpace._block_forms``): a summand that is a tensor space holds a leaf member whose values the summand's
chart-level verb acts on and which :func:`with_values` rebuilds, and a summand that is itself a sum holds a carrier, which goes to the summand's typed verbs. The argument's own kind, a typed element
or coordinates, is read once per call (``DirectSumSpace._cut``).

**The carrier.** A sum cannot mint its own typed element (the element class above ``numerics`` is not a function of the summand spaces), so the
layer that builds the sum installs the mints of its elements in its :class:`~orpheus.numerics.space.CarrierSpec`, the tensor arm's own object: a mint is any callable
``(values=, space=)``, a :class:`~orpheus.numerics.space.Member` subclass (a face field) or a composite's builder (:func:`composite_mint`). The dual of a sum carries the swapped pair, and a derived
sum keeps the carrier where it equals the sum or its all-slot dual and drops it elsewhere, by the one settle rule the base owns (:meth:`~orpheus.numerics.space.FunctionSpace._settled`). A sum built with no mint
(:data:`NO_MINT`) refuses ``zero()`` and ``member()``.

**The metric** is block diagonal and every metric verb acts summand by summand through the summand's own verb, from one cut of its argument: ``apply_metric`` and
``apply_inverse_metric`` take the typed carrier (returned as the same class) and the flat coordinates with a trailing payload kept
(:math:`G \otimes I_P`); ``inner_product`` and ``norm`` take either, and pair as the loop over the summands in label order of each summand's own pairing. A sum has no ``axes``.

What was tried and refused (the amendment record of N05): a second partition type beside the layout (the layout is the partition: a second type
would hold the same index sets twice); the sum stored in its carriers (a twin datum: the carrier derives its space from its blocks and its
labels); the label stored on the carrier with a class default (a default label is a positional guess); a flat-only sum (it deletes the typed chart
production uses); the typed element read by the space (it welds the space to member classes, which are W3's); a derived zero (the element class of
a full field is not a function of its summand spaces). (The fifth item of that record, a carrier pair shared with the tensor space, is reversed: the carrier is the section of the coordinate chart on both arms, one
object.)
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from functools import cached_property
from collections.abc import Hashable, Iterator, Sequence
from typing import Any, Callable, Generic, Optional, TypeAlias, TypeGuard, TypeIs, TypeVar, cast, final

import numpy as np
from numpy.typing import NDArray
from scipy import linalg as scipy_linalg

from orpheus.numerics.coproduct_layout import CoproductLayout
from orpheus.numerics.declaration import Coord, Declaration, Spanned
from orpheus.numerics.space import (
    CarrierSpec,
    Covector,
    FunctionSpace,
    Member,
    Mint,
    TensorSpace,
    declares,
    is_composite_element,
    mint_element,
    require_coordinates,
)
from orpheus.values.content import name_digest

__all__ = [
    "BOUNDARY",
    "BULK",
    "INTERIOR",
    "TRACE",
    "DirectSumSpace",
    "NO_MINT",
    "SpaceArms",
    "bulk_and_trace",
    "composite_mint",
    "is_full_field",
    "with_values",
]

#: The summand labels of the full field: the bulk (volumetric) summand and the trace summand.
BULK = "bulk"
TRACE = "trace"
#: The summand labels of System B's ray instance: the interior summand and the boundary corner.
INTERIOR = "interior"
BOUNDARY = "boundary"

#: The type of the summands of a sum: :class:`~orpheus.numerics.space.FunctionSpace` unless the builder states a narrower one (a trace whose
#: summands are all tensor spaces is ``DirectSumSpace[Face, TensorSpace]``), so :meth:`DirectSumSpace.summand` returns what the sum was built from.
#: Covariant: a sum is frozen, so a sum of tensor spaces is a sum of function spaces.
SummandT = TypeVar("SummandT", bound=FunctionSpace, default=FunctionSpace, covariant=True)

#: The type of the labels of a sum: ``str`` on the full field, the coupled system and the radial legs, and
#: :class:`~orpheus.geometry.face.Face` on a boundary trace (``DirectSumSpace[Face, TensorSpace]``), so a reader of a trace's labels holds faces
#: by type and never narrows a label. Invariant: a label is an argument of :meth:`DirectSumSpace.summand`. Every label of one sum is of one
#: type (the constructor's invariant), and a label's text in the sum's name is ``str(label)``.
LabelT = TypeVar("LabelT", bound=Hashable)


#: No mint installed: the carrier of a sum whose builder installed none. The sum refuses ``zero()`` and ``member()`` (a plain ``Member`` has no ``blocks``, so the sum would cut it as coordinates and not reach its blocks).
NO_MINT = CarrierSpec(member=None, dual_member=None)


def composite_mint(zeros_on: Callable[["DirectSumSpace"], Any]) -> Mint:
    r"""The mint of a sum whose elements are composites: the zero composite ``zeros_on(space)`` with ``values`` as its packed coordinates. The minting space is HANDED to ``zeros_on``, and a ``zeros_on`` MUST mint a member of THAT space, so
    that the completion of a sum mints its own members; the sum does not compare the element's space with the minting space, so nothing here enforces it. What holds it for the production primal mints (the two full fields, the ray's field space, the
    coupled sums, the restriction's codomain) is the gate rows ``test_mb6_a_completion_mints_its_own_members``, ``test_the_completion_mints_its_own_members_and_refuses_the_sums`` and
    ``test_the_hub_sum_and_the_space_of_its_member_mint_their_completions_own_members``. The exception is the three dual mints (the two builders' dual mints of the coupled sum and the restriction's, which selects the parent's), whose
    zero lives on the primal space (#633): the element's own space is what the mint returns."""

    def mint(*, values: Any, space: "DirectSumSpace") -> Any:
        return space.with_coordinates(zeros_on(space), values)

    return mint


def with_values(block: Any, values: NDArray) -> Any:
    r"""The leaf block ``block`` rebuilt with new ``values``: the one place a block that is not itself a sum is rebuilt, whether by a sum's verb or by a
    composite's ``from_flat`` (law L13: the leaf rebuild is spelled once).

    SCOPE-BOUNDARY[guard]
    machinery: members typed by their space, so that a leaf summand mints its own typed member (W3, #707)
    ruling: [ON05-16] of the amendment record in .claude/plans/ontology_w1_spec.md
    revisit: W3, when a leaf summand's ``member`` returns the typed member and this helper retires
    """
    return replace(block, values=values)


#: What the door of a verb makes of an argument: ``(parts, rebuild)``, the operands of the summands (``(label, summand, operand, typed)`` in label order) and the function that puts their answers back as the argument's own kind.
_Cut: TypeAlias = "tuple[tuple[tuple[Hashable, FunctionSpace, Any, bool], ...], Callable[[Sequence[Any]], Any]]"


def _carries_blocks(x: Any) -> bool:
    r"""Whether ``x`` is a carrier of a sum: its type or instance declares ``blocks`` and ``summand_labels`` (read without evaluating ``blocks``). The one predicate of the refusal of an object that is no carrier."""
    return declares(x, "summand_labels") and declares(x, "blocks")


def _is_sum(space: Any) -> TypeIs["DirectSumSpace[Any]"]:
    return isinstance(space, DirectSumSpace)


@final
@dataclass(frozen=True, eq=False, repr=False)
class DirectSumSpace(FunctionSpace, Generic[LabelT, SummandT]):  # concept: space | role: arm | kind: space
    r"""The direct sum :math:`V = \bigoplus_l V_l` of labelled summand spaces, with the block-diagonal metric.

    Parameters
    ----------
    summands : tuple[tuple[LabelT, SummandT], ...]
        The ordered ``(label, space)`` pairs. At least one; the labels are hashable values of one type, the type parameter ``LabelT``
        (strings, or the faces (:class:`~orpheus.geometry.face.Face`) of a boundary trace), pairwise distinct, and a string label is not
        empty. A summand that is itself a sum nests. The summands are typed by the type parameter ``SummandT`` (:class:`~orpheus.numerics.space.FunctionSpace` by default); no runtime check refuses another object (a misuse is the
        caller's, and the formal path is :meth:`of_pairs`).
    carrier : CarrierSpec, keyword-only, default :data:`NO_MINT`
        The mints of the sum's elements and of its dual's (``compare=False``, no part of the identity). The default installs none, and the doors :meth:`zero` and :meth:`dual_zero`
        are the one refusal of a sum that carries none; a consumer asks :attr:`has_zero` and calls the door, and never reads the carrier's fields.

    Attributes
    ----------
    layout : CoproductLayout[LabelT]
        The labelled slices of the flat chart, derived from the summands' sizes (``init=False``).
    """

    summands: tuple[tuple[LabelT, SummandT], ...]
    layout: CoproductLayout[LabelT] = field(init=False, repr=False, compare=False)
    carrier: CarrierSpec = field(default=NO_MINT, repr=False, compare=False, kw_only=True)

    def __post_init__(self) -> None:
        pairs = tuple(self.summands)
        if not pairs:
            raise ValueError("a direct sum needs at least one member space (summand): the empty sum has no coordinates")
        for pair in pairs:
            if not (isinstance(pair, tuple) and len(pair) == 2):
                raise TypeError(f"a direct sum is built from (label, space) pairs; got {pair!r}")
            label = pair[0]
            if not isinstance(label, Hashable) or (isinstance(label, str) and not label):
                raise TypeError(f"a summand label is a hashable value and a string label is not empty; got {label!r}")
            if type(label) is not type(pairs[0][0]):
                raise TypeError(
                    f"the labels of a direct sum are of one type, its label type: {label!r} is a {type(label).__name__} and the first label {pairs[0][0]!r} a {type(pairs[0][0]).__name__}"
                )
        labels = [label for label, _ in pairs]
        repeated = sorted({str(l) for l in labels if labels.count(l) > 1})
        if repeated:
            raise ValueError(f"the labels of a direct sum are pairwise distinct; {repeated} repeat in {[str(l) for l in labels]}")
        if not isinstance(self.carrier, CarrierSpec):
            raise TypeError(f"carrier must be a CarrierSpec, got {type(self.carrier).__name__}")
        layout = CoproductLayout(tuple((label, tuple(s.shape)) for label, s in pairs))
        if layout.sizes != tuple(int(s.n_coordinates) for _, s in pairs):
            raise ValueError(
                f"the layout sizes {layout.sizes} are not the summands' coordinate counts {tuple(s.n_coordinates for _, s in pairs)}"
            )
        object.__setattr__(self, "summands", pairs)
        object.__setattr__(self, "layout", layout)

    @property
    def shape(self) -> tuple[int, ...]:
        r"""The flat length of the chart: the summands' coordinates concatenated."""
        return (self.layout.total_size,)

    @cached_property
    def _name(self) -> str:
        digest = name_digest(tuple((str(label), s.name, s.shape) for label, s in self.summands))
        return f"dsum({' ⊕ '.join(str(label) for label in self.summand_labels)})#{digest}"

    @property
    def name(self) -> str:
        r"""The text ``dsum(L)#D``: ``L`` is the summand labels joined by the glyph ⊕ (one space each side), and ``D`` the content digest of the summands' names and shapes."""
        return self._name

    # ------------------------------------------------------------------
    # Construction and identity
    # ------------------------------------------------------------------

    @classmethod
    def of[S: FunctionSpace](cls, **summands: S) -> "DirectSumSpace[str, S]":
        r"""The sum of the keyword summands, in keyword order: ``of(x=A, y=B)``."""
        return cls.of_pairs(tuple(summands.items()))

    @classmethod
    def of_pairs[L: Hashable, S: FunctionSpace](
        cls, pairs: "tuple[tuple[L, S], ...]", *, carrier: Optional[CarrierSpec] = None,
    ) -> "DirectSumSpace[L, S]":
        r"""The sum of ``(label, space)`` pairs, in order. The carrier is keyword-only on this door alone, so no summand label can collide with it."""
        return DirectSumSpace(summands=tuple(pairs), carrier=NO_MINT if carrier is None else carrier)

    def with_carrier(self, carrier: CarrierSpec) -> "DirectSumSpace[LabelT, SummandT]":
        r"""This sum with the carrier ``carrier`` installed: the same summands, so the same identity (the carrier is no part of it)."""
        return DirectSumSpace(summands=self.summands, carrier=carrier)

    def identity_key(self) -> tuple[Any, ...]:
        r"""The ordered ``(label, summand key)`` pairs, tagged: the labels and the order are identity."""
        return ("dsum", tuple((label, s.identity_key()) for label, s in self.summands))

    @property
    def summand_labels(self) -> tuple[LabelT, ...]:
        r"""The summand labels, in order."""
        return tuple(label for label, _ in self.summands)

    @cached_property
    def _by_label(self) -> dict[LabelT, SummandT]:
        return dict(self.summands)

    def summand(self, label: LabelT) -> SummandT:
        r"""The summand labelled ``label`` (a constant-time lookup); a ``KeyError`` listing the labels otherwise."""
        try:
            return self._by_label[label]
        except KeyError:
            raise KeyError(
                f"{label!r} (a {type(label).__name__}) is not a summand label; the labels (each a "
                f"{' or '.join(sorted({type(held).__name__ for held in self.summand_labels}))}) are {[str(held) for held in self.summand_labels]}"
            ) from None

    def label_holding(self, space: FunctionSpace) -> LabelT:
        r"""The label of the one summand whose space equals ``space``: the label a field living on ``space`` carries when it is lifted onto this sum as a one-system
        element. A lookup, as :meth:`summand` is: a ``ValueError`` by name when ``space`` is the space of no summand (the caller is posing a field on a space this sum does
        not hold) or of several (the space does not say which summand the field is), with the fragment "pose q on the operator's ends" in both."""
        labels = [label for label, s in self.summands if s == space]
        if len(labels) != 1:
            raise ValueError(
                f"DirectSumSpace.label_holding: {space!r} is the space of {len(labels)} summands of {self!r} (the labels are {list(self.summand_labels)}), "
                f"not of exactly one — pose q on the operator's ends."
            )
        return labels[0]

    def leaf(self, *path: Any) -> FunctionSpace:
        r"""The summand at a nested label path: ``leaf("a", "b")`` is ``summand("a").summand("b")``. A path crosses sums of several
        label types (the full field's ``"trace"``, then a face of the trace), so its entries are typed by no one sum's label type, and
        each is looked up by its own sum, which refuses a label it does not hold."""
        found: FunctionSpace = self
        for label in path:
            if not _is_sum(found):
                raise TypeError(f"leaf{path}: {found!r} is not a direct sum, so it has no summand {label!r}")
            found = found.summand(label)
        return found

    def flat_on(self, x: Any, labels: Any) -> Any:
        r"""The forms of the slots named in ``labels`` applied to ``x``, summand by summand where the summand holds the label (the labels a summand does not hold are not applied
        there): the coordinate cut of :meth:`_cut_coordinates` on the admitted coordinates, the same cut that :meth:`apply_metric` and :meth:`apply_inverse_metric` make of coordinates.
        ``x`` is coordinates, as on the tensor arm: a typed element is refused (:func:`~orpheus.numerics.space.require_coordinates`)."""
        require_coordinates(x, "flat_on")
        parts, rebuild = self._cut_coordinates(x, np.asarray(self.leading_coordinates_of(x)))
        return rebuild([s.flat_on(v, held) for (_, s, v, _), held in zip(parts, self._held(labels), strict=True)])

    def sharp_on(self, x: Any, labels: Any) -> Any:
        r"""The inverse of :meth:`flat_on`, summand by summand where the summand holds the label, on coordinates as :meth:`flat_on` is."""
        require_coordinates(x, "sharp_on")
        parts, rebuild = self._cut_coordinates(x, np.asarray(self.leading_coordinates_of(x)))
        return rebuild([s.sharp_on(v, held) for (_, s, v, _), held in zip(parts, self._held(labels), strict=True)])

    def _act_held(self, cut: _Cut, labels: Any) -> Any:
        r"""``apply_form_on`` on each summand's operand of a cut the door made, with the labels that summand holds (:meth:`_held`, the one spelling of the rule), the others passed through,
        rebuilt as the argument's own kind; a summand that is a sum and holds a typed block is acted on by its own body, never by its door, as :meth:`_act` does.

        Why this is not :meth:`_act`: the whole metric acts on EVERY summand and a formless slot carries weight one there, so no summand is skipped and none refuses; a label selection
        passes a summand holding none of its labels through untouched and REFUSES a selected slot that has no form. One body would need both a ``held`` gate and a refusal that the
        whole metric lacks."""
        parts, rebuild = cut
        return rebuild([
            (cast("DirectSumSpace", s)._act_held(self._block_cut(label, s, operand, "apply_form_on"), held) if typed else s.apply_form_on(operand, held)) if held else operand
            for (label, s, operand, typed), held in zip(parts, self._held(labels), strict=True)
        ])

    def apply_form_on(self, x: Any, labels: Any) -> Any:
        r"""The lowering leg's action on ``labels``, summand by summand, in the argument's own kind."""
        return self._act_held(self._cut(x, "apply_form_on"), labels)

    def with_summand(self, label: LabelT, space: FunctionSpace) -> "DirectSumSpace[LabelT]":
        r"""This sum with the summand ``label`` replaced by ``space`` (the order and the labels kept), settled by :meth:`~orpheus.numerics.space.FunctionSpace._settled`: the sum itself, or its memoised dual,
        when the result equals one of them (the carrier kept); otherwise a sum with no carrier: whether this sum's mints make elements of the new summand is its builder's knowledge (a mint that builds on the space it is handed does,
        a mint that closes over the old summand does not), so the caller that knows re-installs the carrier with :meth:`with_carrier`, as the codomain of :class:`~orpheus.numerics.coupled_system.SystemRestrictionOperator` does."""
        self.summand(label)
        return self._settled(DirectSumSpace.of_pairs(tuple((l, space if l == label else s) for l, s in self.summands)))

    def slice_of(self, label: LabelT) -> slice:
        r"""The slice of the flat chart that holds summand ``label``."""
        return self.layout.slice_of(label)

    def tensor_summands(self) -> "Iterator[tuple[NDArray, TensorSpace]]":
        r"""Each summand's own :meth:`~orpheus.numerics.space.FunctionSpace.tensor_summands`, its indices placed through the layout; a nested sum is walked to its leaves."""
        index = np.arange(self.n_coordinates)
        for label, summand in self.summands:
            held = index[self.layout.slice_of(label)]
            for inner, leaf in summand.tensor_summands():
                yield held[inner], leaf

    def axis_index_of_coordinates(self, label: str) -> NDArray:
        r"""The index along the axis ``label`` of every flat coordinate: each summand's answer, placed through the layout (the sum has no axes of its own)."""
        out = np.zeros(self.n_coordinates, dtype=np.intp)
        for name, s in self.summands:
            out[self.layout.slice_of(name)] = s.axis_index_of_coordinates(label)
        return out

    def pack(self, parts: Any) -> NDArray:
        r"""The injections summed: the flat chart of the parts ``{label: array of the summand's shape (and the common payload)}``."""
        return self.layout.pack(parts)

    def unpack(self, flat: Any) -> dict[LabelT, NDArray]:
        r"""The projections: ``{label: the summand's part of the flat chart}``, as views."""
        return self.layout.unpack(flat)

    # ------------------------------------------------------------------
    # The duals: summand-wise, and by label for the factors
    # ------------------------------------------------------------------

    def _make_dual(self) -> "DirectSumSpace":
        return DirectSumSpace.of_pairs(tuple((label, s.dual()) for label, s in self.summands), carrier=self.carrier.dual())

    def factor_labels(self) -> frozenset[str]:
        r"""The factor labels held by the summands of this sum: the union over its summands (summand labels are not factor labels)."""
        return frozenset().union(*(s.factor_labels() for _, s in self.summands))

    def _held(self, labels: Any) -> tuple[frozenset[str], ...]:
        r"""``labels`` parsed as factor labels of the sum, and for each summand, in order, the ones it holds: the one spelling of the per-summand label rule, which the verbs that take labels
        (:meth:`flat_on`, :meth:`sharp_on`, :meth:`completed` and the flips of :meth:`dual` and :meth:`riesz`) all read."""
        parsed = self.factor_labels_in(labels)
        return tuple(parsed & s.factor_labels() for _, s in self.summands)

    def _flip(self, on: Any, verb: Callable[[FunctionSpace, Any], FunctionSpace]) -> "DirectSumSpace":
        pairs = tuple((label, verb(s, mine) if mine else s) for (label, s), mine in zip(self.summands, self._held(on), strict=True))
        return self._settled(DirectSumSpace.of_pairs(pairs))

    def _completion(self, spaces: Sequence[FunctionSpace]) -> "DirectSumSpace":
        r"""The sum of the summands' completions ``spaces``, in order, with this sum's carrier: a completion changes forms and nothing else, so a completion that changes no summand is this sum."""
        if all(new is old for (_, old), new in zip(self.summands, spaces, strict=True)):
            return self
        return DirectSumSpace.of_pairs(tuple(zip(self.summand_labels, spaces, strict=True)), carrier=self.carrier)

    def completed(self, on: Any) -> "DirectSumSpace":
        r"""This sum with the forms of the slots ``on`` replaced by the counting form, summand by summand where the summand holds the label (the carrier kept)."""
        return self._completion([s.completed(held) for (_, s), held in zip(self.summands, self._held(on), strict=True)])

    def _make_euclidean(self) -> "DirectSumSpace":
        r"""The sum of the summands' Euclidean completions (the carrier kept)."""
        return self._completion([s.euclidean() for _, s in self.summands])

    def counting(self) -> "DirectSumSpace":
        r"""The sum of the summands' counting completions (the carrier kept)."""
        return self._completion([s.counting() for _, s in self.summands])

    def functions(self) -> "DirectSumSpace":
        r"""The sum of the summands' spaces of nodal functions, through :meth:`_flip` (a partial flip installs no carrier, :meth:`~orpheus.numerics.space.FunctionSpace._settled`)."""
        return self._flip(self.factor_labels(), lambda s, _mine: s.functions())

    def dual(self, on: Any = None) -> "DirectSumSpace":
        r"""The dual: summand-wise, memoised (``V.dual().dual() is V``); with ``on=`` a set of factor labels, the flip of the factors with those labels
        in the summands that hold them (law L6). An unknown label is a ``KeyError``.
        The carrier follows the settle rule of :meth:`~orpheus.numerics.space.FunctionSpace._settled`: a flip that lands on the dual of every factor returns the memoised dual (with its swapped
        carrier), one that lands on this space returns it, and any other partial flip returns a sum with no carrier (the swapped pair of the whole dual does not mint the elements of a half-flipped space)."""
        if on is None:
            return cast("DirectSumSpace", self._dual)
        return self._flip(on, lambda s, mine: s.dual(on=mine))

    def riesz_refusal(self, on: frozenset[str]) -> Optional[str]:
        r"""Why :meth:`riesz` refuses ``on``, as a value: a label no summand holds, or the first summand holding labels of ``on`` whose own refusal applies (a formless slot)."""
        refusal = self.factor_labels_refusal(on)
        if refusal is not None:
            return refusal
        for (_, summand), mine in zip(self.summands, self._held(on), strict=True):
            refusal = summand.riesz_refusal(mine) if mine else None
            if refusal is not None:
                return refusal
        return None

    def riesz(self, on: Any = None) -> "DirectSumSpace":
        r"""The Riesz image: summand-wise (the chart flipped through each form), or with ``on=`` the factors with those labels (law L6).

        Refused where a flipped slot is formless (the summand's own refusal), whole: nothing half applied is returned.
        The result is settled like every derived sum: it carries a carrier only where it equals this sum or its dual (a Riesz image of a formed sum equals neither, so none is installed)."""
        return self._flip(self.factor_labels() if on is None else on, lambda s, mine: s.riesz(on=mine))

    # ------------------------------------------------------------------
    # The typed element and the two charts
    # ------------------------------------------------------------------

    def _blocks_of(self, x: Any, verb: str) -> tuple[Any, ...]:
        r"""The blocks of a typed element: the one door through which every typed verb reaches them. A refusal names what ``verb`` takes; the blocks are
        admitted by arity and by label, and an object without blocks or summand labels is not a carrier of a sum. The question "is this a typed element" is not asked here: the verbs ask it once, in the door :meth:`_cut`.

        ELEGANCE-DEBT[guard] #666: a composite (a typed element that is not a ``Member``) is admitted by arity and label and not by space, and so is each block it hands down to a summand: a leaf block's
        values go to the summand's chart-level verb without a comparison of the block's space with the summand, and a block that a summand which is a sum receives must itself be a carrier with
        blocks, admitted by arity and label (any other block is refused here, naming what the verb takes). A composite on a DUAL space still labels its blocks with the primal spaces (the role of a
        carrier under a dual arrow is #633), so comparing it would refuse the adjoint's call. Retires when a composite member is compared with this space by content and each block with its summand.
        """
        if not _carries_blocks(x):
            raise AttributeError(
                f"DirectSumSpace.{verb} takes the typed element of the sum (a carrier with blocks, with_blocks and summand_labels); got {type(x).__name__}"
            )
        blocks, labels = tuple(x.blocks), tuple(x.summand_labels)
        if len(blocks) != len(self.summands):
            raise ValueError(
                f"DirectSumSpace.{verb}: the element carries {len(blocks)} blocks but the sum has {len(self.summands)} summands {list(self.summand_labels)} — "
                f"the field/space pairing is inconsistent."
            )
        self.admit_labels(labels, f"DirectSumSpace.{verb}")
        return blocks

    def admit_labels(self, labels: Sequence[Hashable], owner: str) -> None:
        r"""The one comparison of an element's labels with the sum's: the elements of a sum are admitted by label, never by position. A refusal is a ``ValueError`` naming ``owner``,
        the two label tuples and the rule; the typed verbs of the sum and the two doors of the coupled operators (``CoupledOperator`` and ``SystemRestrictionOperator``) all call it."""
        if tuple(labels) != self.summand_labels:
            raise ValueError(
                f"{owner}: the element is labelled {list(labels)} but the sum's summands are {list(self.summand_labels)}; "
                f"the blocks are admitted by label, never by position."
            )

    def _block_forms(self, x: Any, verb: str) -> tuple[tuple[LabelT, FunctionSpace, Any, bool], ...]:
        r"""``(label, summand, block, flat)`` for each block of the typed element ``x``: the ONE place the form of a block is decided, and it is decided by the SUMMAND: a summand that is a tensor space
        holds a leaf member (its ``values`` are the summand's flat chart, acted on through the summand's chart-level verbs and rebuilt through :func:`with_values`), a summand that is itself a sum
        holds a carrier (it goes to the summand's typed verbs). ``flat`` is True for the first case. No admission by the block's space is made here (the #666 tag of :meth:`_blocks_of`)."""
        return tuple((label, s, block, not _is_sum(s)) for (label, s), block in zip(self.summands, self._blocks_of(x, verb)))

    def _cut(self, x: Any, verb: str) -> _Cut:
        r"""The DOOR of every public verb: the argument admitted ONCE and cut into the summands' operands, ``(parts, rebuild)``; the body works on the cut and never asks the space again.
        The kind of the argument is asked here, once per argument, by :func:`~orpheus.numerics.space.is_composite_element` (the one caller of it in the sum; ``flat_on`` refuses a typed element in its own door
        and cuts the coordinates). A typed element is then admitted by what it is: a ``Member`` (a face field) by the space's membership door, :meth:`coordinates_of`, whose identity leg refuses an element of
        another space (whether the element is a ``Member`` is a second question, a separate one from whether it is a composite: a face field is both, a composite of a sum is not, a ``Covector`` is a ``Member`` and not a composite); a composite that is not a ``Member`` by arity and label alone (the #666
        debt of :meth:`_blocks_of`). Coordinates (an array, a ``Covector``, a plain ``Member``) are admitted by :meth:`leading_coordinates_of`, and the admitted coordinates are what the cut reads.
        ``parts`` is ``((label, summand, operand, typed), ...)`` in label order, ``rebuild`` puts the summands' answers back as the argument's own kind."""
        if is_composite_element(x):
            if isinstance(x, Member):
                self.coordinates_of(x)
            return self._cut_composite(x, verb)
        return self._cut_coordinates(x, np.asarray(self.leading_coordinates_of(x)))

    def _cut_composite(self, x: Any, verb: str) -> _Cut:
        r"""The typed half of :meth:`_cut`, with no admission by space: a typed element's operands are its blocks' values (a leaf block) or the block itself (``typed``: a sum's carrier, which goes to that
        sum's body, :meth:`_act`, and never to its door). The recursion into a summand that is a sum calls this on the block."""
        forms = self._block_forms(x, verb)
        parts = tuple((label, s, block if not flat else block.values, not flat) for label, s, block, flat in forms)

        def rebuild(outs: Sequence[Any]) -> Any:
            return x.with_blocks(tuple(with_values(block, np.asarray(out)) if flat else out for (_, _, block, flat), out in zip(forms, outs, strict=True)))

        return parts, rebuild

    def _cut_coordinates(self, x: Any, coordinates: NDArray) -> _Cut:
        r"""The coordinate half of :meth:`_cut`: the ADMITTED ``coordinates`` of ``x`` cut by the layout, a trailing payload kept, and the rebuild that packs the summands' answers
        (as the same class on the same space when a ``Member`` or ``Covector`` came in: the kind that goes in is the kind that comes out)."""
        payload = tuple(coordinates.shape[1:])
        pieces = self.layout.unpack(coordinates)
        parts = tuple((label, s, np.asarray(pieces[label]).reshape(tuple(s.shape) + payload), False) for label, s in self.summands)

        def rebuild(outs: Sequence[Any]) -> Any:
            packed = self.layout.pack({label: np.asarray(out) for (label, _, _, _), out in zip(parts, outs, strict=True)})
            return with_values(x, packed) if isinstance(x, Member) else packed

        return parts, rebuild

    def _not_a_member(self, x: Any, where: str) -> ValueError:
        r"""The one refusal of an element that is not a member of this sum: ``where`` says what the element is on (its space) or what it is a block of."""
        return ValueError(f"{type(x).__name__} {where} is not a member of {self!r}.")

    def _block_cut(self, label: Hashable, summand: FunctionSpace, block: Any, verb: str) -> _Cut:
        r"""The cut of the block that this sum hands to its summand ``label``, which is a sum: the block must be a carrier (it declares ``blocks`` and ``summand_labels``), else it is refused as a non-member of that
        summand, whole and named; a carrier is cut by the summand's typed half, :meth:`_cut_composite`, with no admission by space (the #666 debt of :meth:`_blocks_of`)."""
        if not _carries_blocks(block):
            raise cast("DirectSumSpace", summand)._not_a_member(block, f"(the block of summand {label!r} of {self!r}, for {verb}: no carrier of blocks)")
        return cast("DirectSumSpace", summand)._cut_composite(block, verb)

    def _act(self, cut: _Cut, verb: str, leg: Callable[[FunctionSpace, Any], Any]) -> Any:
        r"""A block-diagonal action on a cut that the door made: the summands' ``leg`` over its parts, in label order, rebuilt as the argument's own kind. A summand that is a sum and holds a typed block is
        acted on by its own body, never by its door.

        Why this is not :meth:`_act_held`: the whole metric acts on every summand (a formless slot is the canonical identification of weight one, so nothing is refused or passed through);
        :meth:`_act_held` acts only where a summand holds a selected label and refuses a selected slot without a form."""
        parts, rebuild = cut
        return rebuild([cast("DirectSumSpace", s)._act(self._block_cut(label, s, operand, verb), verb, leg) if typed else leg(s, operand) for label, s, operand, typed in parts])

    def apply_metric(self, x: Any) -> Any:
        r"""Apply the block-diagonal Hilbert metric :math:`G\odot x`, summand by summand, to the typed element (returned as its own class) or to the flat coordinates."""
        return self._act(self._cut(x, "apply_metric"), "apply_metric", lambda s, v: s.apply_metric(v))

    def apply_inverse_metric(self, x: Any) -> Any:
        r"""Apply the block-diagonal pseudo-inverse metric :math:`G^{+}\odot x`, summand by summand, in either chart."""
        return self._act(self._cut(x, "apply_inverse_metric"), "apply_inverse_metric", lambda s, v: s.apply_inverse_metric(v))

    def _admit(self, x: Any) -> _Cut:
        r"""The first step of the pairing: the argument admitted ONCE and cut, by the door of every verb (:meth:`_cut`)."""
        return self._cut(x, "inner_product")

    def _pair(self, a: _Cut, b: _Cut) -> float:
        r"""The second step of the pairing, on the cuts the door made: the loop over the summands in label order of each summand's own pairing, accumulated left to right in IEEE doubles. The order is the code's, not
        the interpreter's (``sum`` of floats is compensated since CPython 3.12) and not NumPy's pairwise sum; a summand that is a sum is paired by its own body, and a leaf summand by its own ``inner_product``."""
        total = 0.0
        for (label, s, ox, tx), (_, _, oy, ty) in zip(a[0], b[0], strict=True):
            total += cast("DirectSumSpace", s)._pair(self._block_cut(label, s, ox, "inner_product"), self._block_cut(label, s, oy, "inner_product")) if tx or ty else s.inner_product(ox, oy)
        return float(total)

    def metric_diagonal(self) -> Optional[NDArray]:
        r"""The summands' diagonals concatenated in label order, or ``None`` if any summand is not diagonal."""
        diagonals = tuple(s.metric_diagonal() for _, s in self.summands)
        if any(d is None for d in diagonals):
            return None
        return np.concatenate([np.asarray(d).reshape(-1) for d in diagonals])

    @property
    def rank(self) -> int:
        r"""The sum of the summands' ranks."""
        return int(sum(s.rank for _, s in self.summands))

    def kernel_on(self, on: Any) -> Declaration:
        r"""The summands' kernels of the slots each holds, each placed at its offset in the flat chart's label order."""
        parts = tuple(s.kernel_on(held) for (_, s), held in zip(self.summands, self._held(on), strict=True))
        n = sum(part.n for part in parts)
        dim = sum(part.dim for part in parts)
        if not all(isinstance(part, Coord) for part in parts):
            return Coord(n, tuple(range(n))) if dim == n else Spanned(n, ("direct sum kernel", parts), dim)
        index = np.arange(n)
        coordinates = [index[self.slice_of(label)][cast(Coord, part).array()] for label, part in zip(self.summand_labels, parts, strict=True)]
        return Coord(n, tuple(int(i) for i in np.concatenate(coordinates)))

    def kernel_basis_on(self, on: Any) -> NDArray:
        r"""The summands' kernel bases of the slots each holds, block diagonally, in the flat chart's label order."""
        return np.asarray(scipy_linalg.block_diag(*(s.kernel_basis_on(held) for (_, s), held in zip(self.summands, self._held(on), strict=True))))

    @property
    def negative(self) -> int:
        r"""The negative directions of the sum: the sum over the summands', so that a signed summand refuses :meth:`norm` (issue #706)."""
        return int(sum(s.negative for _, s in self.summands))

    @property
    def unit(self) -> NDArray:
        r"""The coordinates of the constant function 1: the summands' units concatenated in label order."""
        return np.concatenate([np.asarray(s.unit).reshape(-1) for _, s in self.summands])

    @property
    def integral(self) -> Covector:
        r"""The summands' integration co-vectors concatenated in label order, minted as a :class:`Covector` of the dual sum."""
        return Covector(values=np.concatenate([np.asarray(s.integral.values).reshape(-1) for _, s in self.summands]), space=self.dual())

    @property
    def has_coordinate_cone(self) -> bool:
        r"""The conjunction of the summands' answers, a nested sum answering through its own: False if any summand answers False, otherwise True."""
        return all(s.has_coordinate_cone for _, s in self.summands)

    # ------------------------------------------------------------------
    # The element: the inverse of the coordinate chart
    # ------------------------------------------------------------------

    @property
    def has_zero(self) -> bool:
        r"""Whether the layer that built this sum installed the mint of its elements."""
        return self.carrier.member is not None

    @property
    def has_dual_zero(self) -> bool:
        r"""Whether the layer that built this sum installed the mint of its dual's elements."""
        return self.carrier.dual_member is not None

    def _minted(self, mint: Optional[Mint], values: NDArray, owner: str, on: Optional["DirectSumSpace"] = None, what: str = "zero-element factory") -> Any:
        r"""The element the installed ``mint`` makes of the packed ``values`` on ``on`` (this sum by default); the one refusal of a sum that carries none (:func:`~orpheus.numerics.space.mint_element`)."""
        space = self if on is None else on
        if mint is not None and values.size != space.n_coordinates:
            raise ValueError(
                f"DirectSumSpace.{owner}: values.size = {values.size} but the sum has {space.n_coordinates} coordinates ({list(space.summand_labels)} of sizes {space.layout.sizes})"
            )
        return mint_element(mint, values, space, what)

    def zero(self) -> Any:
        r"""The zero typed element of the sum, minted by the mint its builder installed; the one refusal of a sum that carries none.

        SCOPE-BOUNDARY[guard]
        machinery: member classes that follow their space by type, so that the element class of a sum is a function of its space's content (W3)
        ruling: issue #707 (second comment, 2026-11-11) and [ON05-4] of the amendment record in .claude/plans/ontology_w1_spec.md
        revisit: W3, when the zero element is derived from the summands and no mint is installed
        """
        return self._minted(self.carrier.member, np.zeros(self.n_coordinates), "zero")

    def dual_zero(self) -> Any:
        r"""The zero typed element of the dual of the sum (the cotangent-side zero), minted by the dual mint its builder installed; refused where none is.

        SCOPE-BOUNDARY[guard]
        machinery: member classes that follow their space by type, so that the element class of a sum is a function of its space's content (W3)
        ruling: issue #707 (second comment, 2026-11-11) and [ON05-4] of the amendment record in .claude/plans/ontology_w1_spec.md
        revisit: W3, when the zero element of the dual is derived from the summands and no mint is installed
        """
        return self._minted(self.carrier.dual_member, np.zeros(self.n_coordinates), "dual_zero", self.dual(), "DUAL zero-element factory")

    def member(self, coordinates: NDArray) -> Any:
        r"""The typed element with these flat coordinates, minted by the installed mint: the inverse of :meth:`coordinates_of`.

        The chart's inverse reads its argument as real coordinates in the flat chart's order, whatever array holds them (the same reading every other
        space's ``member`` makes); :meth:`with_coordinates`, which rebuilds a given element, takes the flat vector as it is."""
        return self._minted(self.carrier.member, np.asarray(coordinates, dtype=float).ravel(), "member")

    def with_coordinates(self, x: Any, coordinates: NDArray) -> Any:
        r"""The typed element ``x``, its class and everything it carries kept, rebuilt with these flat coordinates.

        Each block is rebuilt from its part of the coordinates: a block of a sum summand by that summand's own :meth:`with_coordinates`, a leaf block
        through :func:`with_values` (the form decided once, by the summand, :meth:`_block_forms`). This is the one place a flat chart is cut into the blocks of an element whose members carry spaces (law L13): the cut is the layout's, and ``Composite._from_flat`` is written over it. ``CoupledField.from_flat`` is the one other cut: it
        cuts by its members' own flat sizes and delegates each piece to the member's ``from_flat``, because a member of the ravellable protocol need not carry a space.
        """
        flat = np.asarray(coordinates)
        if flat.size != self.n_coordinates:
            raise ValueError(
                f"DirectSumSpace.with_coordinates: flat.size = {flat.size} but the sum has {self.n_coordinates} coordinates ({list(self.summand_labels)} of sizes {self.layout.sizes})"
            )
        parts = self.layout.unpack(flat)
        blocks = []
        for label, s, block, flat_block in self._block_forms(x, "with_coordinates"):
            # A block of a sum summand is rebuilt by that summand's typed verb; a leaf block keeps its class and takes the part.
            blocks.append(with_values(block, parts[label]) if flat_block else cast("DirectSumSpace", s).with_coordinates(block, parts[label]))
        return x.with_blocks(tuple(blocks))

    def coordinates_of(self, x: Any) -> Any:
        r"""The flat coordinates of ``x``: a typed element (its ``to_flat``, summands in label order) after the identity leg (its space equals this one),
        a plain :class:`~orpheus.numerics.space.Member` of the sum, or a bare array (the base's shape leg). An object that has ``blocks`` is sent to the typed door, which refuses it by name unless it is a carrier
        (:func:`_carries_blocks`: ``blocks`` AND ``summand_labels``); the two questions differ because a carrier without labels must be refused by name here and not read as a bare array. Neither is
        :func:`~orpheus.numerics.space.is_composite_element`, which asks the kind of an argument of a verb and is asked once, by :meth:`_cut`."""
        if isinstance(x, (np.ndarray, Member)) or not hasattr(x, "blocks"):
            return super().coordinates_of(x)
        self._blocks_of(x, "coordinates_of")
        space = x.space
        if space != self:
            raise self._not_a_member(x, f"on {space!r}")
        return np.asarray(x.to_flat(), dtype=float)


#: The closed sum of the spaces: a tensor space or a direct sum. A parameter branched on by arm is typed with it; one that is not is typed ``FunctionSpace``.
SpaceArms: TypeAlias = TensorSpace | DirectSumSpace


def is_full_field(space: FunctionSpace) -> TypeGuard[DirectSumSpace]:
    r"""Whether ``space`` is the full field: a direct sum whose summand labels are exactly ``(bulk, trace)``.

    The one place the question "is this the full field?" is asked; it answers from the arm and the summand labels and nothing else, never by arity and never by the summands' own types
    (that the bulk is a tensor space is :func:`bulk_and_trace`'s refusal, one question later). A sum labelled ``(bulk, trace)`` whose bulk is itself a sum is a full field here, so that the
    caller that branches on this predicate and then reads the bulk meets the bulk refusal and not a silent fall-through.
    """
    match space:
        case DirectSumSpace():
            return space.summand_labels == (BULK, TRACE)
        case _:
            return False


def bulk_and_trace(space: FunctionSpace, *, owner: str) -> tuple[TensorSpace, FunctionSpace]:
    r"""The bulk and the trace summands of a full-field sum, or a refusal naming ``owner``.

    Accepts by :func:`is_full_field` (the labels ``bulk``, ``trace``) and never by arity: a ray instance (``interior``, ``boundary``) and a coupled sum are refused. The bulk is a tensor space
    by type: a full field whose bulk summand is not one is refused here, once, so that the interior the callers read off the full field carries axes.

    SCOPE-BOUNDARY[guard]
    machinery: operator ends typed by their space, so that an operator's domain says which sum it takes (W2 of the chart, operators on true ends)
    ruling: [ON05-3] and [ON05-19] of the amendment record in .claude/plans/ontology_w1_spec.md
    revisit: W2
    """
    if not is_full_field(space):
        raise TypeError(f"{owner} needs a composite DirectSumSpace labelled ({BULK!r}, {TRACE!r}) (the full field); got {space!r}")
    bulk = space.summand(BULK)
    if not isinstance(bulk, TensorSpace):
        raise TypeError(f"{owner} needs the bulk summand of the full field to be a tensor space; got {bulk!r}")
    return bulk, space.summand(TRACE)
