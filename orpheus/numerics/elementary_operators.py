r"""The elementary operators: concrete leaves built on the operator algebra.

:mod:`orpheus.numerics.operator` holds the ALGEBRA of linear operators:
:class:`~orpheus.numerics.operator.LinearOperator`, its sums, products,
tensor products, the inverse, the adjoint
:math:`\sharp\circ\mathrm{dual}\circ\flat`, the dual and the Riesz operators.
This module holds the concrete operators and constructors that are
INSTANCES built on that algebra and which the algebra itself does not need:

- the structural index maps :class:`PermutationOperator` and
  :class:`TraceRestrictionOperator`, with their shared extent check
  :func:`checked_space_extent`;
- the pointwise multiplier :class:`DiagonalOperator`;
- the rank-one dyad :class:`RankOneOperator` and its constructor :func:`outer`.

In the concept order of :mod:`orpheus.numerics` this module sits one step
downstream of ``operator``: it imports the algebra, and the algebra never
imports it (``tests/gates/numerics/test_concept_order.py``). The definitions
moved here verbatim from ``operator.py``; behaviour is unchanged. The sum of
tensor products that lived here retired at package S2: a sum of tensor
products is an :class:`~orpheus.numerics.operator.OperatorSum` whose words
are :class:`~orpheus.numerics.operator.TensorProductOperator` (#260 decides
whether separability earns its own type).

The zero maps :class:`~orpheus.numerics.operator.ZeroOperator` and
:class:`~orpheus.numerics.operator.ZeroMorphism` moved here too, and went
back the same day (the user's ruling, 2026-10-19): the zero of
:math:`\mathrm{Hom}(V, W)` is the additive identity of the algebra, as
:class:`~orpheus.numerics.operator.IdentityOperator` is its multiplicative
one, so it belongs to the algebra.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Optional, TypeVar, cast, overload

import numpy as np

from orpheus.numerics.declaration import Coord
from orpheus.numerics.operator import (
    DescentVerdict,
    Domain,
    InverseOperator,
    LinearOperator,
    MissingAdjoint,
    NotInvertible,
    PointwiseOperator,
    StoredEndsOperator,
    TensorProductOperator,
    _injective_leak,
    adjointable,
)
from orpheus.numerics.coordinate_space import coordinates
from orpheus.numerics.identification import Identification
from orpheus.numerics.space import FunctionSpace, TensorSpace
from orpheus.numerics.vector import Vector

if TYPE_CHECKING:
    from orpheus.numerics.functional import Functional

#: A bound space keeps its own type through :func:`checked_space_extent`: the check reads the extent and returns the space it was given.
_S = TypeVar("_S", bound="FunctionSpace")

__all__ = [
    "PermutationOperator",
    "TraceRestrictionOperator",
    "checked_space_extent",
    "DiagonalOperator",
    "RankOneOperator",
    "outer",
]


def _array_along_axis(owner: str, x: np.ndarray, axis: int) -> np.ndarray:
    r"""``x`` as an array that has ``axis``, refused with ``ValueError`` where it has not (a typed member of a sum space reads as a 0-d object array): the carrier parse of an index gather.

    The refusal is typed because the adjoint door's exact test reads it: an input form an operator does not take is a refusal, and the test then feeds the next form.

    SCOPE-BOUNDARY[guard] an index gather reads an array, and any other carrier is refused.
    machinery: the carrier specification of a space, which states the form an operand arrives in
    ruling: SQ107.1 and SQ108.3, ``scratch/ontology/w2/spec/rulings_spec.md``
    revisit: W3, ``CarrierSpec``
    """
    array = np.asarray(x)
    if not -array.ndim <= axis < array.ndim:
        raise ValueError(f"{owner}: an input of shape {array.shape} has no axis {axis}; this operator reads an array, not a {type(x).__name__}.")
    return array


def _sources(domain: "FunctionSpace", indices: np.ndarray, axis: int) -> np.ndarray:
    r""":math:`\sigma`, one entry per codomain coordinate: the domain coordinate the gather along ``axis`` by ``indices`` reads into it, by index arithmetic on the slots."""
    return np.take(np.arange(domain.n_coordinates).reshape(domain.shape), indices, axis=axis).ravel()


def _gather_descends(domain: "FunctionSpace", codomain: "FunctionSpace", sources: np.ndarray, identification: Identification) -> Optional[DescentVerdict]:
    r"""The law of the gather :math:`\gamma : V \to W`, :math:`(\gamma x)_j = x_{\sigma(j)}`: it descends iff every dead coordinate it gathers lands on a dead coordinate of :math:`W`.

    Let :math:`D_X` be the coordinates the form of :math:`X` annihilates, :math:`\ker G_X = \operatorname{span}\{e_i : i \in D_X\}` where that kernel is a coordinate set. :math:`\gamma` sends
    :math:`e_{\sigma(j)}` to :math:`e_j` and every other basis vector to zero, distinct :math:`j` from distinct vectors, so :math:`\gamma \ker G_V = \operatorname{span}\{e_j : \sigma(j) \in D_V\}`,
    which lies in :math:`\ker G_W` iff :math:`\sigma(j) \in D_V \Rightarrow j \in D_W`. A permutation is the gather with :math:`\sigma = \pi`. ``None`` where either kernel is not a coordinate set.
    """
    V, W = identification.kernel(domain), identification.kernel(codomain)
    if not (isinstance(V, Coord) and isinstance(W, Coord)):
        return None
    landed = np.flatnonzero(np.isin(sources, V.array()))
    return DescentVerdict.DESCENDS if np.all(np.isin(landed, W.array())) else DescentVerdict.LEAKS


def _scatter_descends(domain: "FunctionSpace", codomain: "FunctionSpace", sources: np.ndarray, identification: Identification) -> Optional[DescentVerdict]:
    r"""The law of the gather's dual, the scatter :math:`\gamma^{\mathsf T} : W^* \to V^*`, which sends :math:`e_j` to :math:`e_{\sigma(j)}`: it descends iff :math:`j \in D_{W^*} \Rightarrow \sigma(j) \in D_{V^*}`
    (:func:`_gather_descends` states :math:`\sigma` and :math:`D`). ``None`` where either kernel is not a coordinate set."""
    W, V = identification.kernel(codomain.dual()), identification.kernel(domain.dual())
    if not (isinstance(V, Coord) and isinstance(W, Coord)):
        return None
    return DescentVerdict.DESCENDS if np.all(np.isin(sources[W.array()], V.array())) else DescentVerdict.LEAKS


class PermutationOperator(StoredEndsOperator):  # concept: restrict | role: arm | kind: morphism.operator
    r"""Index permutation along a configurable axis: :math:`(P x)_i = x_{\pi(i)}`.

    For a permutation :math:`\pi : \{0, \ldots, N-1\} \to \{0, \ldots, N-1\}`
    represented as an integer array ``perm`` of length :math:`N`, the
    apply action gathers entries along ``axis`` according to ``perm``:

    .. math::

        (P\,x)_{i_0 \ldots i_{a-1}\,j\,i_{a+1} \ldots} \;=\;
        x_{i_0 \ldots i_{a-1}\,\pi(j)\,i_{a+1} \ldots}

    The transpose is the inverse permutation :math:`\pi^{-1}`, computed
    once at construction via ``np.argsort(perm)``.

    ⭐ **Ask the algebra whether it is an involution; there is no flag.**
    Until G6.3 step 5 this class carried an ``is_involution`` attribute,
    set at construction from ``perm[perm] == np.arange(N)``. It is retired,
    and the retirement is the *point* rather than a tidy-up: an involution
    is a claim about :math:`P \circ P`, so it needs that composition to
    exist, and the composition is exactly what the operator algebra already
    knows how to form and to refuse. Spell it::

        (P @ P).apply(x)        # same-space: compare against x
        P @ P                   # cross-space: IncompatibleOperatorComposition

    The second line is the whole argument. A permutation bound
    :math:`\Gamma_+ \to \Gamma_-` — every specular kernel the SN realizer
    builds — has no square, and a stored ``bool`` had to answer *something*
    anyway. `[M]` for ONE physical law (a mirror about ``x`` on ``xmin``)
    the raw index test answered ``True`` on ``gauss_legendre(4/8)``,
    ``product(4,4)`` and ``level_symmetric(6)`` and ``False`` on
    ``lebedev(17)`` — an answer tracking the quadrature's local index
    ordering rather than the mirror, and unfalsifiable at every row because
    the flag's documented purpose (self-adjointness in the unweighted inner
    product) is undefined between two different spaces. Routing the
    question through ``@`` replaces a value that could be wrong with a
    composition that cannot be formed. A full-space rule like the mirror
    pairing
    :meth:`~orpheus.numerics.quadrature.Quadrature.ordinate_permutation`
    derives for a reflection IS an involution on
    :math:`\{0, \ldots, N-1\}`, and asks and answers as one; periodic
    shifts and rotational reorderings are not.

    A permutation is always invertible (:math:`P^{-1} = P^T`), and its
    inverse is ALGEBRA-CLOSED: :meth:`inverse` returns the inverse
    permutation as a first-class :class:`PermutationOperator` (#226
    taxonomy step 1) whose ``apply`` is the same
    ``np.take(·, inverse_perm)`` gather as :meth:`apply_transpose`.

    Parameters
    ----------
    perm
        1-D integer array of length :math:`N` whose entries are a
        permutation of :math:`\{0, \ldots, N-1\}`. Validated at
        construction; rejecting duplicates and out-of-range entries
        with :class:`ValueError`.
    axis
        Tensor axis along which the permutation acts. The operator
        broadcasts on every other axis.
    domain, codomain : FunctionSpace
        The spaces this permutation (both required keywords) maps between. For the SN deck
        transformation — a specular mirror realized as a **length-1 chain**
        (campaign step G6.3, issue **#330**) — these are
        :math:`\Gamma_+(f)` and :math:`\Gamma_-(f)`, and binding them is
        what makes ``@`` refuse a mis-composed chain and ``.H`` the
        metric-aware Hilbert adjoint rather than the bare transpose.
        Both extents are checked against :attr:`n` along :attr:`axis` at
        construction, because a mis-bound space is SILENT at apply-time.

    Attributes
    ----------
    perm : np.ndarray
        Forward permutation :math:`\pi`, as 1-D ``intp`` array.
    inverse_perm : np.ndarray
        Inverse permutation :math:`\pi^{-1}`, precomputed via
        :func:`numpy.argsort`.
    axis : int
        The tagged tensor axis.
    n : int
        Length of the permuted axis.
    """

    def __init__(
        self, perm: np.ndarray, axis: int = 0,
        *,
        domain: FunctionSpace,
        codomain: FunctionSpace,
    ) -> None:
        perm = np.asarray(perm, dtype=np.intp)
        if perm.ndim != 1:
            raise ValueError(
                f"PermutationOperator perm must be 1-D; got shape {perm.shape}"
            )
        n = perm.size
        # Validate: perm is a true permutation of {0, ..., n-1}.
        if n == 0 or not (
            perm.min() == 0
            and perm.max() == n - 1
            and np.unique(perm).size == n
        ):
            raise ValueError(
                "PermutationOperator perm must be a permutation of "
                f"{{0, ..., {n - 1}}}; got {perm!r}."
            )
        self.perm = perm
        self.inverse_perm = np.argsort(perm)
        self.axis = int(axis)
        self.n = n
        super().__init__(domain=domain, codomain=codomain)
        checked_space_extent(self.domain, n, axis=self.axis, owner="PermutationOperator", role="domain")
        checked_space_extent(self.codomain, n, axis=self.axis, owner="PermutationOperator", role="codomain")

    def apply(self, x: np.ndarray) -> np.ndarray:
        return np.take(_array_along_axis("PermutationOperator", x, self.axis), self.perm, axis=self.axis)

    def apply_transpose(self, x: np.ndarray) -> np.ndarray:
        return np.take(_array_along_axis("PermutationOperator", x, self.axis), self.inverse_perm, axis=self.axis)

    # ── descent: the gather with sigma = pi ───────────────────────────
    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r""":func:`_gather_descends` with :math:`\sigma = \pi`."""
        return _gather_descends(self.domain, self.codomain, _sources(self.domain, self.perm, self.axis), identification)

    def inverse_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r""":math:`P^{-1} : W \to V` is the gather by :math:`\pi^{-1}` (:func:`_gather_descends`)."""
        return _gather_descends(self.codomain, self.domain, _sources(self.codomain, self.inverse_perm, self.axis), identification)

    def dual_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r""":func:`_scatter_descends` with :math:`\sigma = \pi`."""
        return _scatter_descends(self.domain, self.codomain, _sources(self.domain, self.perm, self.axis), identification)

    # NO ``solve``: the inverse is ALGEBRA-CLOSED —
    # :meth:`inverse` returns the inverse permutation as a first-class
    # forward whose ``apply`` is the SAME ``np.take(·, inverse_perm)``
    # gather (P^{-1} = P^T, bit-identical) — so solving is
    # ``.inverse().apply(b)``; ``apply_transpose`` keeps the gather as
    # the Euclidean-transpose verb.

    @property
    def is_invertible(self) -> bool:
        return True  # P^{-1} = P^T — a permutation is always invertible

    def inverse(self) -> "PermutationOperator":
        r"""Return :math:`P^{-1}` as a first-class :class:`PermutationOperator`.

        Built on the precomputed :attr:`inverse_perm` — its :meth:`apply`
        is the SAME integer gather as this operator's :meth:`solve` /
        :meth:`apply_transpose` (bit-identical: no arithmetic at all), and
        ``argsort`` of a permutation is exactly involutive in integer math,
        so :math:`(P^{-1})^{-1}` reproduces :attr:`perm` EXACTLY (§13 I2).

        ⭐ **The binding is INVERTED, not carried and not dropped.**
        :math:`P : V \to W` has :math:`P^{-1} : W \to V`, so the spaces
        swap. Dropping them instead — which is what this returned before
        the ends could be bound (G6.3 step 5) — would be the quieter bug of
        the two: the inverse would compose with anything, and the
        deck transformation's return leg would lose exactly the typing the
        forward leg had just been given.
        """
        return PermutationOperator(
            self.inverse_perm, axis=self.axis,
            domain=self.codomain, codomain=self.domain,
        )

    @property
    def is_adjointable(self) -> bool:
        return True


@overload
def checked_space_extent(space: _S, expected: int, *, axis: int = 0, owner: str, role: str) -> _S: ...


@overload
def checked_space_extent(space: None, expected: int, *, axis: int = 0, owner: str, role: str) -> None: ...


def checked_space_extent(
    space: Optional[_S],
    expected: int,
    *,
    axis: int = 0,
    owner: str,
    role: str,
) -> Optional[_S]:
    r"""Refuse a bound space whose extent contradicts a stored length.

    ⭐ **Why this exists as a shared primitive.** An operator that carries BOTH
    a length (``n_total``, ``n``, ``n_inflow``, ``len(cos_w)``) and a bound
    space is describing the SAME fact twice, and the two can disagree. That
    disagreement
    is **invisible at apply-time** — the arrays still broadcast, so the operator
    computes a plausible wrong answer — which makes construction the only place
    it can be caught.

    The redundancy is transitional: the tree-wide mandate (**#330**) retires
    the lengths in favour of MANDATORY spaces — G6.5 (2026-08-07) measured why
    the retirement cannot land sooner (binding is optional this era, and the
    space-less arms must still name their extents). Until then this keeps the
    pair honest, and it is one routine rather than four because four operators
    now need it
    (:class:`TraceRestrictionOperator`, :class:`PermutationOperator`,
    :class:`~orpheus.sn.boundary.angular.PartialCurrentOperator`,
    :class:`~orpheus.sn.boundary.angular.IsotropicEmissionOperator`) — well
    past the threshold at which a repeated check earns extraction.

    Parameters
    ----------
    space : FunctionSpace or None
        The bound space, or ``None`` while binding remains optional.
    expected : int
        The length the operator stores for that end.
    axis : int
        Which of the space's axes the length describes.
    owner, role : str
        Names for the error message — the class and which end (``"domain"`` /
        ``"codomain"``).

    Returns
    -------
    FunctionSpace or None
        ``space`` unchanged (and of its own type) when consistent, so callers can assign the result.
    """
    if space is None:
        return None
    if not 0 <= axis < len(space.shape):
        raise ValueError(
            f"{owner} {role}={space!r} has {len(space.shape)} axes, so "
            f"axis={axis} is out of range."
        )
    actual = space.shape[axis]
    if actual != expected:
        raise ValueError(
            f"{owner} {role}={space!r} has extent {actual} along axis {axis}, "
            f"but this operator's {role} is {expected} rows. The space and the "
            f"length describe the SAME fact and disagree; a mis-bound space is "
            f"SILENT at apply-time because the arrays still broadcast."
        )
    return space


class TraceRestrictionOperator(StoredEndsOperator):  # concept: restrict | role: arm | kind: morphism.operator
    r"""Restriction onto an index subset along an axis:
    :math:`(\gamma_S x)_i = x_{S(i)}`.

    Given a **sorted, unique** index set
    :math:`S \subset \{0, \ldots, N-1\}` of size :math:`m < N`, the apply
    action gathers those entries along ``axis``, producing an array whose
    length along that axis is :math:`m` rather than :math:`N`:

    .. math::

        \gamma_S : \mathbb{R}^N \to \mathbb{R}^m, \qquad
        (\gamma_S\,x)_j \;=\; x_{S(j)}.

    The transpose is the **scatter** — zeros everywhere, the input written
    back into the selected rows:

    .. math::

        \iota_S = \gamma_S^{\mathsf T} : \mathbb{R}^m \to \mathbb{R}^N,
        \qquad
        (\iota_S\,y)_i \;=\;
        \begin{cases} y_j & i = S(j) \\ 0 & i \notin S. \end{cases}

    Relation to :class:`PermutationOperator` — a **sibling, not a
    subclass**. The mechanism is the same ``np.take`` gather with a
    non-square index array, but the algebra is different in kind: a
    permutation is a bijection (invertible, with an algebra-closed
    :meth:`~PermutationOperator.inverse`), whereas a
    restriction is **rank-deficient by construction** and has a scatter
    transpose rather than an inverse. Inheriting would have promised
    guarantees this type cannot honour.

    Why it exists
    -------------

    These are the **trace operators** :math:`\gamma_\pm` of the affine
    boundary form :math:`\gamma_-\psi = R\,G\,\gamma_+\psi + q` — the very
    maps the theory page names, which the codebase had spelled three
    different ways and typed as none of them. Every one of those spellings
    is a composition of this operator and its transpose:

    ================================================  ==================
    spelling found in the boundary subsystem          is
    ================================================  ==================
    a slice-write ``out[sel] = full[sel]``             :math:`\iota_S \circ \gamma_S`
    a dense diagonal multiply by an inflow mask        :math:`\iota_S \circ \gamma_S`
    a sparse tensor zeroing the inflow rows            :math:`I - \iota_S \circ \gamma_S`
    ================================================  ==================

    (That third spelling was a class of its own, ``IncomingOrdinateMaskTensor``,
    until campaign phase **B3.3** retired it: once B3.2 narrowed the SN law's
    domain to :math:`\Gamma_+`, the rows it preserved left the operator's
    domain and it lost its last construction site. Note it is
    :math:`I - \iota_S \circ \gamma_S`, whose range is
    :math:`\Gamma_+ \oplus \Gamma_{\text{tan}}` — the face partition is
    THREE-way, so "not inflow" was never "outflow".)

    and the observation that ``P_in ∘ P_out = 0`` stops being a curiosity:
    it is :math:`\gamma_- \circ \iota_+ = 0`, true because two disjoint
    index sets have nothing to hand each other.

    Guards, and what each one prevents
    ----------------------------------

    **Sorted** is canonical form, and it is load-bearing one tier up: the
    local↔global remap lives on the half-trace VIEW, in the record of its
    restricted angular axis
    (:meth:`~orpheus.numerics.axis.Restriction.positions_of`) — the
    embedding data is the view's — and its ``searchsorted`` haystack
    carries, on the canonical trace-builder path, the same VALUES as this
    gather's index array (two objects; the agreement is CHECKED at binding —
    ERR-077 — not assumed). One ascending spelling per subspace means the
    gather, the view's row order, and the metric restriction are three
    views of one selection that cannot drift. (The positions of a subset of
    the kept rows are a prefix of them only in 1-D, so a hand-written
    ``arange`` is right on a slab and wrong in 2-D.)

    **Unique** because a repeated row is not a restriction — the transpose
    would silently drop all but one contribution, and the pair would stop
    satisfying :math:`\gamma_S \circ \iota_S = I`.

    **The shape guard on apply** is the one a hand-rolled reduced
    permutation does not have: fed a full-length input it returns a
    same-shaped array of *wrong values*, with no raise. Measured. Here a
    domain mismatch is a loud ``ValueError`` naming both lengths.

    Structurally NON-invertible — the restriction discards rows — so it
    declares no ``inverse()``; misuse is a static error rather than a
    silent wrong answer. (A restriction covering *every* row is the
    identity in disguise; use :class:`~orpheus.numerics.operator.IdentityOperator` for that.)

    Parameters
    ----------
    indices : np.ndarray
        Sorted, unique row indices in ``[0, n_total)`` — the subspace this
        operator restricts onto.
    n_total : int
        Length of the FULL axis, i.e. the domain's extent along ``axis``.
    axis : int
        Axis to gather along. Trailing axes broadcast, so this composes as
        a :class:`~orpheus.numerics.operator.TensorProductOperator` factor.
    domain : FunctionSpace
    codomain : TensorSpace
        The spaces this restriction maps between (both required keywords) — for a boundary trace,
        :math:`\gamma_\pm : \Gamma(f) \to \Gamma_\pm(f)`. Binding them is what
        makes ``.H`` the **Hilbert** adjoint :math:`G_V^{-1}\gamma^{\mathsf T}G_W`
        rather than the bare Euclidean transpose, and what lets ``@`` refuse a
        mis-composed chain (campaign step G6.3, issue **#330**).

        ⭐ **Checked against** ``n_total`` **and** ``indices`` **at
        construction**, so the space and the length cannot disagree. That
        matters because they are redundant *today*: ``n_total`` /
        :attr:`n_restricted` are lengths standing where a space belongs, and
        the guard is what keeps the duplication honest until the tree-wide
        mandate (#330) retires them in favour of MANDATORY spaces. (G6.5,
        2026-08-07, measured why the retirement cannot land sooner: binding
        is optional this era, and the trace-less arm must still name its
        extent. What G6.5 did move is the local↔global remap, which lives
        with the half-trace's index data, on the view's restricted axis.) A
        binding that contradicts its own lengths is the one failure this
        class cannot detect any other way — the shapes still broadcast, so
        the wrong answer would be silent.
    """

    def __init__(
        self, indices: np.ndarray, n_total: int, axis: int = 0,
        *,
        domain: FunctionSpace,
        codomain: TensorSpace,
    ) -> None:
        idx = np.asarray(indices, dtype=np.intp)
        if idx.ndim != 1:
            raise ValueError(
                f"TraceRestrictionOperator indices must be 1-D; got shape "
                f"{idx.shape}."
            )
        n_total = int(n_total)
        if n_total <= 0:
            raise ValueError(
                f"TraceRestrictionOperator n_total must be positive; got "
                f"{n_total}."
            )
        if idx.size and (idx.min() < 0 or idx.max() >= n_total):
            raise ValueError(
                f"TraceRestrictionOperator indices must lie in "
                f"[0, {n_total}); got min={idx.min()}, max={idx.max()}."
            )
        if np.unique(idx).size != idx.size:
            raise ValueError(
                "TraceRestrictionOperator indices must be unique — a repeated "
                "row is not a restriction: the scatter transpose would drop "
                f"all but one contribution. Got {idx!r}."
            )
        if idx.size > 1 and not np.all(idx[1:] > idx[:-1]):
            raise ValueError(
                "TraceRestrictionOperator indices must be SORTED ascending — "
                "one canonical spelling per subspace, matching the half-trace "
                "view's own row order (whose `positions_of` searchsorts the same "
                f"array). Got {idx!r}; pass `np.sort(indices)`."
            )
        self.indices = idx
        self.n_total = n_total
        self.axis = int(axis)
        super().__init__(domain=domain, codomain=codomain)
        self._checked_space(self.domain, n_total, "domain")
        self._checked_space(codomain, idx.size, "codomain")
        self._check_codomain_rows(codomain)

    @classmethod
    def onto(cls, view: "TensorSpace", summand: "TensorSpace") -> "TraceRestrictionOperator":
        r"""The restriction of a face summand onto one of its views, its indices read from the view's own restricted angular axis.

        The view must EQUAL the summand restricted at those indices (the angular factor replaced by ``Axis.restricted(indices)``
        with whole subquotient and the factor's own variance): a view of another face, or one cut from another axis, is refused, so the
        pair cannot disagree about which rows are kept. A view whose indices meet the angular factor's kernel is refused by
        :class:`~orpheus.numerics.factor.Factor` when the restricted summand is built.

        ELEGANCE-DEBT[guard] #761: the two refusals exist because the view and the operator are minted apart (the holder cuts the view and then builds the operator from it);
        they retire when one arrow, an operator built from ``(summand, "angular", rows)`` that mints its own codomain, makes the view its codomain, so that a view that is not the
        summand restricted at the operator's rows cannot be spelled.

        Raises
        ------
        ValueError
            If the view's angular axis is not a restriction, or the view is not the summand restricted at its indices.
        """
        restriction = view.axis("angular").restriction
        if restriction is None:
            raise ValueError("TraceRestrictionOperator.onto: the view's angular axis is not a restriction (it was not cut by Axis.restricted)")
        indices = restriction.indices
        expected = summand.restricted_on("angular", indices)
        if view != expected:
            raise ValueError(
                f"TraceRestrictionOperator.onto: the view is not the summand restricted at the view's indices {indices}: "
                f"it belongs to another face or was cut from another axis"
            )
        slot = summand.labels.index("angular")
        return cls(np.asarray(indices, dtype=np.intp), summand.shape[slot], axis=slot, domain=summand, codomain=view)

    def _checked_space(self, space: _S, expected: int, role: str) -> _S:
        """Refuse a space whose extent along :attr:`axis` contradicts the length."""
        return checked_space_extent(
            space, expected,
            axis=self.axis, owner="TraceRestrictionOperator", role=role,
        )

    def _check_codomain_rows(self, codomain: TensorSpace) -> None:
        """Refuse a codomain whose angular rows are not the rows this gather reads.

        Extent alone is not enough (**ERR-077**): the gather
        emits rows in :attr:`indices` order, and a codomain whose angular axis
        is a restriction (a half-trace view, cut by
        :meth:`~orpheus.numerics.axis.Axis.restricted`) declares its own kept
        rows and its parent axis. Its kept rows must be the SAME rows, and its
        parent must be the domain's angular axis, or the view's
        :meth:`~orpheus.numerics.axis.Restriction.positions_of` answers a row
        order this gather never produces, or the view was cut from another
        angular axis (another rule).
        The parent comparison reads the INDEX SET of the angular axis alone (its
        points and support, not its weighting), so it does not tell two faces
        apart: the faces of one rule share their points, and the slab's ``xmin``
        and ``xmax`` share their whole angular axis. The refusal of a cut
        taken from another face is :meth:`onto`'s, which compares the view with
        the summand restricted at the view's own indices (a raw constructor call
        with another face's cut is admitted until the view and the operator are minted together: ``ELEGANCE-DEBT[guard]`` #761).
        The agreement is CHECKED where the pair is bound rather than assumed,
        read from the view's restricted axis. A codomain with no angular
        axis, or one whose angular axis is not a restriction (the measure
        space of a kernel gauge's gather), declares no rows and is checked by
        its extent alone.
        """
        if "angular" in codomain.labels:
            declared = codomain.axis("angular").restriction
            parent = self.domain.axis("angular").index_set_key if isinstance(self.domain, TensorSpace) and "angular" in self.domain.labels else None
            if declared is not None and (declared.indices != tuple(int(i) for i in self.indices) or (parent is not None and declared.parent_key != parent)):
                raise ValueError(
                    f"TraceRestrictionOperator: the bound codomain {codomain!r} keeps the angular rows {list(declared.indices)} of its parent "
                    f"axis, but this gather reads rows {self.indices.tolist()} of the domain's angular axis — same extent, different rows "
                    f"or the rows of another angular axis. The view's positions_of would answer a row order the gather does not emit (ERR-077)."
                )

    @property
    def n_restricted(self) -> int:
        """Extent of the codomain along :attr:`axis`."""
        return int(self.indices.size)

    def apply(self, x: np.ndarray) -> np.ndarray:
        x = _array_along_axis("TraceRestrictionOperator", x, self.axis)
        if x.shape[self.axis] != self.n_total:
            raise ValueError(
                f"TraceRestrictionOperator.apply: input has "
                f"{x.shape[self.axis]} rows along axis {self.axis}, but this "
                f"restriction's DOMAIN is the full space of {self.n_total}. "
                f"Passing the restricted space back in ("
                f"{self.n_restricted} rows) is the likely mistake — the "
                f"restriction consumes the full trace and emits the subspace, "
                f"not the reverse."
            )
        return np.take(x, self.indices, axis=self.axis)

    def apply_transpose(self, x: np.ndarray) -> np.ndarray:
        r"""The scatter :math:`\iota_S` — zeros, then write the selected rows."""
        x = _array_along_axis("TraceRestrictionOperator", x, self.axis)
        if x.shape[self.axis] != self.n_restricted:
            raise ValueError(
                f"TraceRestrictionOperator.apply_transpose: input has "
                f"{x.shape[self.axis]} rows along axis {self.axis}, but the "
                f"scatter's DOMAIN is the restricted space of "
                f"{self.n_restricted}. Passing the full space in "
                f"({self.n_total} rows) is the likely mistake."
            )
        full_shape = list(x.shape)
        full_shape[self.axis] = self.n_total
        out = np.zeros(full_shape, dtype=x.dtype)
        sel: list = [slice(None)] * x.ndim
        sel[self.axis] = self.indices
        out[tuple(sel)] = x
        return out

    # ── descent: the gather's own law, read on slots ──────────────────
    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r""":func:`_gather_descends` with :math:`\sigma` the rows :attr:`indices` of :attr:`axis`."""
        return _gather_descends(self.domain, self.codomain, _sources(self.domain, self.indices, self.axis), identification)

    def dual_descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r""":func:`_scatter_descends` with the same :math:`\sigma`."""
        return _scatter_descends(self.domain, self.codomain, _sources(self.domain, self.indices, self.axis), identification)

    # NO local↔global remap here: it lives on the half-trace view's restricted
    # angular axis (``Restriction.positions_of``) — the embedding data is the
    # view's, and on the canonical builder path the view's row order and
    # this operator's gather are the same array by construction.

    # NO ``inverse()``: a restriction is rank-deficient by construction.
    # The transpose is the scatter, NOT an inverse — ``ι ∘ γ`` is the
    # projector onto the subspace, not the identity on the full space.

    @property
    def is_invertible(self) -> bool:
        return False

    @property
    def is_adjointable(self) -> bool:
        return True


class DiagonalOperator(PointwiseOperator):  # concept: multiplier | role: arm | kind: morphism.operator
    r"""Diagonal (pointwise) multiplication by a coefficient placed on a fixed domain shape.

    The coefficient :math:`c` occupies the positions ``spans`` of a domain of
    shape ``shape`` and is constant over the complementary positions:

    .. math::

        (D x)_{\mathbf{i}} \;=\;
        c_{\,\mathbf{i}|_{\rm spans}} \; x_{\mathbf{i}} ,

    the tensor action :math:`M_c \otimes I` along the positions the
    coefficient does not span. The placement is fixed when the operator is
    built, never read off an operand: the coefficient is stored once,
    expanded on the complement (:attr:`placed_coefficient`, a view, no copy),
    and every operand is parsed at the exact domain shape on every run
    (:func:`~orpheus.numerics.coordinate_space.coordinates`), so numpy's
    broadcast closure cannot extend an operand to the coefficient's shape.

    Its owner knows the domain. ``MultiplicationOperator`` mints its engine
    with the bulk's shape and the positions its cross section spans, read by
    axis label (:meth:`~orpheus.numerics.space.TensorSpace.positions_spanned_by`);
    a 1-D weight on one axis is the placement ``spans=(k,)``.

    Its Euclidean transpose is itself (a real-valued coefficient), so
    :meth:`apply_transpose` is the same code path as :meth:`apply`. Its
    HILBERT adjoint is itself only under a diagonal metric: a field
    multiplier does not commute with a dense metric (issue #625), and a
    spaceless member has no metric to take the adjoint against, so its
    ``.H`` refuses (:class:`~orpheus.numerics.operator.PointwiseOperator`);
    inside a composite with bound ends the composite's adjoint is posed.

    A field is an element of its space's function algebra, so it names that
    space: built with ``space``, :attr:`domain` and :attr:`codomain` report it
    and the field is placed at construction, never by a neighbour. Built
    without one (the interim; ELEGANCE-DEBT[ends] #330 (W2b) retires it with the 138
    constructions that pass none) both ends are ``None`` and the sum and the
    product skip the field.
    Invertible iff every coefficient entry is non-zero — the
    VALUE-dependent arm of the split: :meth:`inverse` is declared and
    :meth:`solve` divides, both refusing eagerly
    (:class:`~orpheus.numerics.operator.NotInvertible`) on a zero entry.

    Parameters
    ----------
    coefficient : np.ndarray
        The coefficient field :math:`c`.
    shape : tuple of int
        The domain shape, the exact shape of every operand.
    spans : tuple of int
        The domain positions the coefficient occupies, increasing, one per
        coefficient axis; ``shape[spans[i]] == coefficient.shape[i]``.
    space : FunctionSpace, optional
        The space the field acts on, whose shape is ``shape``; ``None`` (the
        interim) leaves the field without ends.

    Notes
    -----
    Until U1b (2026-10-30) the engine had two modes: a rank-agnostic 1-D
    ``axis`` mode, whose placement was read off each operand's rank, and a
    ``broadcast_axes`` mode that checked only the operand's rank. Both
    admitted operands numpy would broadcast (`[M]` the SN collision engine
    took ``(8, 2, 1)`` for ``(8, 2, 12)``, silently, with asserts on).
    """

    def __init__(
        self,
        coefficient: np.ndarray,
        *,
        shape: tuple[int, ...],
        spans: tuple[int, ...],
        space: Optional[FunctionSpace] = None,
    ) -> None:
        coeff = np.asarray(coefficient, dtype=float)
        domain = tuple(int(n) for n in shape)
        placed_on = tuple(int(k) for k in spans)
        if len(placed_on) != coeff.ndim or list(placed_on) != sorted(set(placed_on)) or (
            placed_on and not 0 <= placed_on[0] <= placed_on[-1] < len(domain)
        ):
            raise ValueError(
                f"DiagonalOperator: spans {placed_on} must be increasing, distinct "
                f"positions of the shape {domain}, one per coefficient axis "
                f"(the coefficient has rank {coeff.ndim})."
            )
        if tuple(domain[k] for k in placed_on) != coeff.shape:
            raise ValueError(
                f"DiagonalOperator: a coefficient of shape {coeff.shape} does not "
                f"fill the positions {placed_on} of the shape {domain}."
            )
        if space is not None:
            if not isinstance(space, FunctionSpace):
                raise TypeError(f"DiagonalOperator: space is a FunctionSpace or None; got {space!r}.")
            if tuple(space.shape) != domain:
                raise ValueError(
                    f"DiagonalOperator: the space has shape {tuple(space.shape)}, not the domain shape {domain}."
                )
        self.space = space
        self.coefficient = coeff
        self.shape = domain
        self.spans = placed_on
        #: The positions the coefficient is constant over (the identity factor).
        self.broadcast_axes = tuple(k for k in range(len(domain)) if k not in placed_on)
        #: The coefficient expanded on :attr:`broadcast_axes`, once (a view).
        self.placed_coefficient = np.expand_dims(coeff, self.broadcast_axes)

    def descends_by_law(self, identification: Identification) -> Optional[DescentVerdict]:
        r"""An injective diagonal between a larger kernel and a smaller one leaks; otherwise no statement."""
        return _injective_leak(self, identification)

    @property
    def domain(self) -> Optional[FunctionSpace]:
        """The space the field acts on; ``None`` for a field built without one."""
        return self.space

    @property
    def codomain(self) -> Optional[FunctionSpace]:
        """The space the field maps into: its own, a field being an endomorphism."""
        return self.space

    @property
    def weights(self) -> np.ndarray:
        """The 1-D coefficient vector (the historical ``weights`` name).

        Available only when the coefficient spans one position; reading it on
        a multi-axis coefficient raises rather than returning an N-D array
        under a 1-D name.
        """
        if self.coefficient.ndim != 1:
            raise AttributeError(
                "DiagonalOperator.weights is a one-position coefficient's vector; "
                f"this operator's coefficient has shape {self.coefficient.shape} "
                f"on spans={self.spans}. Use .coefficient instead."
            )
        return self.coefficient

    def apply(self, x: np.ndarray) -> np.ndarray:
        return self.placed_coefficient * coordinates(np.asarray(x), self.shape, owner="DiagonalOperator.apply")

    def apply_transpose(self, x: np.ndarray) -> np.ndarray:
        # A real-valued diagonal is its own transpose.
        return self.apply(x)

    def solve(self, b_vec: np.ndarray) -> np.ndarray:
        # The value-dependent guard (Pattern 4 heritage: never a silent
        # IEEE NaN on a σ=0 division — the legacy bare-σ path had no gate).
        if not self.is_invertible:
            raise NotInvertible(
                "DiagonalOperator.solve requires non-zero coefficient "
                "entries; this operator has at least one zero entry."
            )
        b_arr = coordinates(np.asarray(b_vec), self.shape, owner="DiagonalOperator.solve")
        return b_arr / self.placed_coefficient

    def solve_transpose(self, b_vec: np.ndarray) -> np.ndarray:
        # A real diagonal is its own transpose, so (D^T)^{-1} = D^{-1}.
        return self.solve(b_vec)

    @property
    def is_injective(self) -> bool:
        """No coefficient entry is zero: the field kills no vector."""
        return self.is_invertible

    @property
    def is_invertible(self) -> bool:
        # Invertible iff every coefficient entry is non-zero (D^{-1} = 1/c).
        return bool(np.all(self.coefficient != 0.0))

    @property
    def is_transpose_invertible(self) -> bool:
        # D^T = D, so the transposed solve exists exactly when the solve does.
        return self.is_invertible

    def inverse(self) -> "InverseOperator":
        r"""Return :math:`D^{-1}` as an :class:`~orpheus.numerics.operator.InverseOperator` over this leaf.

        Delegation, NOT a reciprocal-coefficient twin: the returned
        object's ``apply`` IS :meth:`solve` (the division ``b / c``),
        bit-identical — whereas a reciprocal-coefficient ``DiagonalOperator`` (``1/c`` on the same
        ``shape`` and ``spans``) would multiply
        by a rounded reciprocal and drift by an ulp. The generic name is
        the honest one (round-trip alone earns exactly
        "InverseOperator"; a diagonal division carries no distinguishing
        invariant beyond it).
        """
        if not self.is_invertible:
            raise NotInvertible(
                "DiagonalOperator.inverse requires non-zero coefficient "
                "entries; this operator has at least one zero entry."
            )
        return InverseOperator(self)



class RankOneOperator(LinearOperator):  # concept: natural | role: twin | kind: morphism.operator
    r"""The rank-1 dyad :math:`|v\rangle\langle w|` — a reconstruction column ⊗ a functional row.

    A :class:`RankOneOperator` is the outer product of a **reconstruction**
    vector :math:`v` (the column, an output direction) and a
    :class:`~orpheus.numerics.functional.Functional` :math:`\langle w|` (the
    row, the contraction). Its action on a carrier :math:`x` is

    .. math::

        (\,|v\rangle\langle w|\,)\,x \;=\; v \,\cdot\, \langle w, x\rangle ,

    i.e. ``reconstruction * functional.evaluate(x)``: the functional contracts
    :math:`x` to the inner product :math:`\langle w, x\rangle` (with
    ``keepdims`` on the contracted axis), and the reconstruction broadcasts back
    over that length-1 axis. The functional OWNS the contraction (its weight and
    axis); the operator only broadcasts — so the matvec routes THROUGH
    ``functional.evaluate`` and there is no parallel inline reduction to drift
    from it.

    Build instances with :func:`outer` (the readable verb,
    ``outer(reconstruction, functional)``). A genuine ``M × K`` rank-1 operator
    (``v ∈ ℝ^M``, ``w ∈ ℝ^K``, ``M ≠ K``) is legal — there is no same-shape
    constraint between the column and the row (the old ``left.shape ==
    right.shape`` check was an artifact of the square-only legacy form).

    Native to the multigroup fission emission
    :math:`F = |\chi\rangle\langle\nu\Sigma_f| =
    \texttt{outer}(\chi,\ \mathrm{ReactionRateFunctional}(\nu\Sigma_f))`
    (Grand Report v3 §15): the production-rate co-vector
    :math:`\langle\nu\Sigma_f, \phi\rangle = \sum_{g'}\nu\Sigma_{f,g'}\phi_{g'}`
    is the
    :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
    row, and the emission spectrum :math:`\chi` is the reconstruction column.
    Fission is the **rank-1 (single-mode) degenerate** of the multi-mode
    scattering kernel ``R∘Λ∘M`` (a :class:`~orpheus.numerics.frame.FrameBase`
    manages the analogous *stack* of dyads); see
    :mod:`orpheus.transport.operators.integral_kernel_operator`.

    Relation to :class:`~orpheus.numerics.operator.TensorProductOperator`
    -------------------------------------------

    A :class:`RankOneOperator` satisfies the TP-factor contract (it acts on the
    functional's contracted axis and broadcasts on the others), so it composes
    as a TP factor when the algebra wants the type-visible separable form:

    .. code-block:: python

        F_kernel = outer(chi, InnerProductFunctional(nu_sigma_f, axis=0)) & IdentityOperator()

    The :class:`~orpheus.numerics.operator.IdentityOperator` factor advertises the spatial-axis broadcast;
    the TP fold reduces to :meth:`RankOneOperator.apply` bit-identically
    (``IdentityOperator.apply`` returns ``x``).

    Adjointable exactly when the row is an
    :class:`~orpheus.numerics.functional.InnerProductFunctional` (the usual
    case, including its
    :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
    specialisation) — the VALUE-dependent arm on the adjoint axis. Rank-1
    operators are **structurally non-invertible** (no ``inverse()`` declared —
    the kernel is the orthogonal complement of the row along the contracted axis),
    but they DO have a **transpose**: :meth:`apply_transpose` is the dual dyad
    :math:`|w\rangle\langle v|` — swap the column :math:`v` with the row's
    weight :math:`w`, contracting :math:`\langle v,\cdot\rangle` over the same
    axis. This is the Euclidean transpose :math:`A^{T}`; the metric-correct
    Hilbert adjoint :math:`A^\dagger = G^{-1}A^{T}G` is the
    :attr:`~LinearOperator.H` wrapper's job. The fission adjoint
    :math:`F^\dagger\psi^* = \nu\Sigma_f\,(\chi\cdot\psi^*)` is exactly this
    dyad-swap (#276). A nonlinear / opaque functional has no dual
    column, so such a dyad advertises ``apply`` only. See
    :ref:`operator-adjoint`.

    Parameters
    ----------
    reconstruction : Vector | numpy.ndarray
        The column :math:`v` — the output direction the inner product is
        broadcast against. Aligns with the carrier on the complement of the
        functional's contracted axis; its size on that axis is the output
        dimension ``M``.
    functional : Functional
        The row co-vector :math:`\langle w|` — contracts the carrier to
        :math:`\langle w, x\rangle` over its own axis (typically the leading
        group axis for the multigroup reaction rate). Usually an
        :class:`~orpheus.numerics.functional.InnerProductFunctional` (generic)
        or a
        :class:`~orpheus.transport.reaction_rate_functional.ReactionRateFunctional`
        (the domain-typed reaction rate).

    Notes
    -----
    Bit-identity with the legacy ``(right * x).sum(axis, keepdims) * left``
    formulation is preserved because
    :meth:`~orpheus.numerics.functional.InnerProductFunctional.evaluate` performs
    that exact ``(w * x).sum(axis, keepdims=True)`` reduction — the same numpy
    primitive, the same axis, the same order — and the reconstruction broadcast
    is elementwise. IEEE-754 pairwise-reduction order is preserved.
    """

    def __init__(
        self,
        reconstruction: "Vector | np.ndarray",
        functional: "Functional",
    ) -> None:
        # The dyad |v⟩⟨w|: ``reconstruction`` is the column (output) vector v;
        # ``functional`` is the row co-vector ⟨w| that OWNS the contraction (its
        # weight and axis). NO same-shape guard — a genuine M×K rank-1 operator
        # (M ≠ K) is legal; the functional validates its own contraction against
        # the carrier at apply time (the old left.shape == right.shape check was
        # an artifact of the square-only legacy form, not a real constraint).
        self.reconstruction = reconstruction
        self.functional = functional

    @property
    def domain(self) -> Optional["FunctionSpace"]:
        r"""``None`` — a DOCUMENTED Optional (the S4-amendment's fourth
        answer): the dyad's two vectors are bare arrays that carry no
        spaces today, so there is nothing honest to derive. The owning
        flip is CS4c's kernel binding (``FissionKernel``'s dyad bound to
        its Energy space), where the row/column gain their spaces and
        this override narrows.
        """
        return None

    @property
    def codomain(self) -> Optional["FunctionSpace"]:
        r"""``None`` — see :attr:`domain` (the CS4c-owned debt)."""
        return None

    @property
    def is_adjointable(self) -> bool:
        # The VALUE-dependent arm on the ADJOINT axis: the dual dyad
        # |w⟩⟨v| exists iff the row ⟨w| is a genuine co-vector whose
        # weight IS the dual column — an InnerProductFunctional (the
        # ReactionRateFunctional specialisation included). A nonlinear /
        # opaque functional has no dual column. Mirrors — and gates —
        # the apply_transpose realization below. Whether ``.H`` is POSED is a
        # separate question (:func:`~orpheus.numerics.operator.posed`): this dyad's ends are ``None``
        # (the CS4c debt), so ``.H`` refuses while ``.dual()`` runs.
        from orpheus.numerics.functional import InnerProductFunctional

        return isinstance(self.functional, InnerProductFunctional)

    def apply(self, x: np.ndarray) -> np.ndarray:
        # |v⟩⟨w| x = v · ⟨w, x⟩. The functional IS the contraction — it returns
        # the inner product ⟨w, x⟩ with ``keepdims`` on the contracted axis, and
        # the reconstruction broadcasts back over that length-1 axis. Routing the
        # matvec THROUGH ``functional.evaluate`` is what makes the row-factor a
        # first-class object (no parallel inline reduction to drift from it).
        recon = np.asarray(getattr(self.reconstruction, "values", self.reconstruction))
        return recon * self.functional.evaluate(x)

    def apply_transpose(self, x: np.ndarray) -> np.ndarray:
        # The dual dyad: (|v⟩⟨w|)ᵀ = |w⟩⟨v|. The transpose swaps the column and
        # the row — the new column is the old row's weight w (the dual column),
        # the new row is ⟨v| (the old reconstruction as a co-vector on the SAME
        # contracted axis). So Aᵀx = w · ⟨v, x⟩, the Euclidean transpose (the .H
        # wrapper adds the metric). Reuses the InnerProductFunctional contraction
        # primitive — single source of truth with the forward `apply` row-factor.
        from orpheus.numerics.functional import InnerProductFunctional

        # The isinstance IS the narrowing (the same fact is_adjointable
        # advertises): the body reads the IPF-typed row's .weight/.axis.
        if not isinstance(self.functional, InnerProductFunctional):
            raise MissingAdjoint(
                "RankOneOperator.apply_transpose requires the row functional to "
                "be an InnerProductFunctional (a co-vector with a dual column); "
                f"got {type(self.functional).__name__} — a nonlinear functional "
                "has no dual column."
            )
        column = np.asarray(
            getattr(self.functional.weight, "values", self.functional.weight)
        )
        dual_row = InnerProductFunctional(
            np.asarray(getattr(self.reconstruction, "values", self.reconstruction)),
            axis=self.functional.axis,
        )
        return column * dual_row.evaluate(x)


def outer(
    reconstruction: "Vector | np.ndarray",
    functional: "Functional",
) -> RankOneOperator:
    r"""Build the rank-1 dyad :math:`|v\rangle\langle w|` from a column and a co-vector.

    The universal constructor for a rank-1 :class:`~orpheus.numerics.operator.LinearOperator`: a
    :class:`~orpheus.numerics.vector.Vector` (or ``ndarray``) ``reconstruction``
    :math:`v` (the column, the output direction) tensored with a
    :class:`~orpheus.numerics.functional.Functional` ``functional`` :math:`\langle w|`
    (the row, the contraction). The action is

    .. math::

        (\,|v\rangle\langle w|\,)\,x \;=\; v \,\cdot\, \langle w, x\rangle ,

    i.e. ``reconstruction * functional.evaluate(x)``. Every separable rank-1
    operator in the algebra is one of these; the multi-mode generalisation is a
    sum of dyads managed by a :class:`~orpheus.numerics.frame.FrameBase` (the
    spectral / block-term decomposition). The canonical transport instance is
    the fission emission kernel
    :math:`F = \texttt{outer}(\chi,\ \mathrm{ReactionRateFunctional}(\nu\Sigma_f))`
    (see :class:`~orpheus.transport.operators.fission.FissionOperator`).
    """
    return RankOneOperator(reconstruction, functional)
