r"""N10b, the face-carrier gates (rows B1, B2, B3 (production half), B7, B8, B9, B11 and B5's production leg of the specification; issue #760): a face field is the element of its sum, and the sum has one body per verb.

The numerics half (B3 and B4 on toy sums, B5, B6) is ``tests/gates/numerics/w1/test_carrier_protocol.py``; the re-take of the composite record is held by the row B10 of ``test_composite_record_bytes.py``. Every name that exists only
after the unit is read inside the row's body, so collection succeeds at the base and each row fails with its own line.

Populations. (P1) the leaves of the ``FaceField`` family, enumerated at run time by a walk of ``__subclasses__`` after every module of ``orpheus.transport`` and ``orpheus.sn`` is imported (11 at least: the 8 flux and source/sink
classes and the 3 residual classes), on the spaces of their family. (P2) the 40 face sums (the angular trace of 25 fixtures, the 12 radial sums of the harness sphere and cylinder at 1, 2 and 3 groups, the 3 diffusion scalar traces)
and their 40 all-slot duals. (P3) the 33 composites of ``test_direct_sum_on_problems``. (P4) the 25 fixtures of the angular traces.

First red at the base (counts are floors, R12): B1, B2 and B3 red on every (leaf, space) pair and on 80 of 80 spaces (no face field carries ``summand_labels``, ``blocks``, ``with_blocks`` or ``block``; ``has_zero`` is False on the 40 sums and
their 40 duals); B7 red (the leaf-on-sum cell reads 306 of 576 decisions); B9 red (16 of 33 composites differ in bytes between the bare door, the packed ``np.sum``, and the typed pairing, the loop); B11 red (``block`` is absent:
``AttributeError`` on 130 of 130 ordered pairs); B8 is green at the base by design (the base's flat arm IS the packed sum: the independent statement the loop is held to, with its teeth in the mutations).

Mutations (in process, restored in a ``finally``; none on disk): B1, ``with_blocks`` returning a plain ``Member``, labels reordered, ``zip`` without ``strict``, ``block`` hard-coded to ``Member``; B2, ``block`` returning a copy; B3, one install removed,
``_make_dual`` not swapping, ``dual_member`` the source/sink class; B7, a leaf block put on a sum summand by ``object.__setattr__``, the carrier removed from the family; B8, the loop dropping its last summand, a metric through ``apply_inverse_metric``,
an operand accumulated twice; B9, the bare arm restored; B11, ``Covector.evaluate`` contracting ``x.values`` unchecked.

The plain re-pose (#794, ruling O794-U2: one door law, a dual is refused, its member being a ``Covector``): B1, B12 and B15 built role leaves on duals, which the doors refuse in the plain interpreter and ``-O`` strips. Their mutations, in process,
plain: ``_is_primal`` returning True reddens B1 and B15; ``FaceField._require_door`` a no-op reddens B1 and B15; ``TensorSpace.member`` minting a plain ``Member`` reddens B1;
``DirectSumSpace._cut`` without the composite member's identity leg reddens B12 on a face-field probe; ``leading_coordinates_of`` without the identity leg reddens B12 on a ``Covector`` probe; ``_block_cut`` admitting a block by its
space reddens B12 and B15.

Tolerance and host: every row is exact (bytes, identity, counts) or compares the pairing with the packed hand statement within ``2 n eps sum|terms|``, the bound of any two associations of the same ``n`` terms (rigorous on every host).
"""

from __future__ import annotations

import collections
import contextlib
from collections.abc import Callable, Iterator
from typing import Any

import numpy as np
import pytest

from orpheus.numerics.identification import WHOLE
from orpheus.numerics.operator import RieszLeg


from tests.gates.cross_method.w1 import _composite_probe_population as pop
from tests.gates.cross_method.w1 import _face_carrier_population as fp
from tests.gates.cross_method.w1 import _snapshot as snap
from tests.gates.cross_method.w1 import test_direct_sum_on_problems as dsp

pytestmark = pytest.mark.foundation

N_LEAVES_AT_LEAST = 11


def _require(cond: object, msg: str) -> None:
    if not cond:
        pytest.fail(msg)


def _family_of(leaf: type) -> str:
    for family, members in fp.FAMILY_LEAVES.items():
        if leaf.__name__ in [name for _, name in members]:
            return family
    return ""


#: The (leaf, primal space) pairs measured at N12 (#794): every leaf on every face sum of its family (117 = 25 x 3 angular + 6 x 3 radial interior + 6 x 3 radial boundary + 3 x 2 scalar). A floor: the leaves are walked at run time (R12).
N_PAIRS = 117


def _door(family: str) -> Callable[[Any], bool]:
    """The door predicate of a family (:func:`~orpheus.numerics.trace.carries` over the family's content): the question the role classes ask under ``__debug__``, answered here in both interpreters."""
    from orpheus.numerics import trace as T

    return {"angular": T.is_angular_trace, "scalar": T.is_hemispheric_trace, "radial_interior": T.is_radial_interior, "radial_boundary": T.is_radial_boundary}[family]


def _pairs() -> list[tuple[str, type, Any]]:
    """``(space name, leaf, space)`` over every leaf on the primal face sums of its family. The all-slot dual is not a space of a role leaf (ruling O794-U2: its member is a ``Covector``), so it is not in the population; B1 reads its refusal."""
    sums = fp.face_sums()
    out = []
    for leaf in fp.leaves():
        for name, family, space in sums:
            if family == _family_of(leaf):
                out.append((name, leaf, space))
    return out


def _field(leaf: type, space: Any) -> Any:
    return leaf(values=fp.packed_probe(int(space.n_coordinates)), space=space)


@pytest.mark.rests_on("tests/gates/cross_method/w1/test_one_door_law.py::test_the_one_door_law_on_the_twenty_cells_and_the_twenty_first")
def test_every_face_field_leaf_is_a_carrier_of_its_sum() -> None:
    """B1. Each concrete leaf of the family (enumerated at run time) answers the carrier protocol on every primal face sum of its family (117 of 117 pairs): ``summand_labels`` are the space's, ``blocks`` are one per summand in label order and each block has the class
    the SUMMAND's own ``member`` mints (a ``Member``) on the summand as its space, the field is a composite element, ``with_blocks(blocks)`` is a new object of the same class on the same space with equal bytes, and
    a tuple one block short and a tuple one block long each raise ``ValueError``. Non-vacuity: at least 11 leaves, the 8 listed and the 3 residual among them, every one mapped to a family.

    The dual half (ruling O794-U2: one door law; a dual is refused, its member being a ``Covector``). Until N12 this row also built every leaf on the all-slot dual and read Covector blocks from it; the dual is not a space of a role leaf, so the
    carrier protocol there was the leaf class's and not the space's. What survives, on the 117 duals: in both interpreters the family's door predicate refuses the dual and every summand of the dual mints a ``Covector`` (the class
    the dual's blocks had); in the plain interpreter every leaf refuses the dual at construction with its own door message (117 of 117: the per-leaf question G6 does not ask, since G6 offers the four flux classes only); under ``-O`` the door is
    stripped and the construction is accepted (the declared edge, the doors refuse only without ``-O``: the user's standing ruling of 2026-10-30)."""
    from orpheus.numerics.space import Covector, is_composite_element

    found = fp.leaves()
    names = {c.__name__ for c in found}
    _require(len(found) >= N_LEAVES_AT_LEAST, f"the walk found {len(found)} leaves, expected at least {N_LEAVES_AT_LEAST}: {sorted(names)}")
    _require(fp.LISTED_EIGHT | fp.RESIDUAL_THREE <= names, f"leaves missing from the walk: {sorted((fp.LISTED_EIGHT | fp.RESIDUAL_THREE) - names)}")
    unmapped = sorted(c.__name__ for c in found if not _family_of(c))
    _require(not unmapped, f"leaves of no family in the population helper: {unmapped}")
    pairs = _pairs()
    _require(len(pairs) >= N_PAIRS, f"the population holds {len(pairs)} (leaf, space) pairs, expected at least {N_PAIRS}")
    refused = accepted = 0
    for name, leaf, space in pairs:
        dual = space.dual()
        where = f"{leaf.__name__} on {name} (dual)"
        _require(not _door(_family_of(leaf))(dual), f"{where}: the door of the family admits the dual")
        cut = dual.layout.unpack(fp.packed_probe(int(dual.n_coordinates)))
        for label, summand in dual.summands:
            _require(type(summand.member(np.asarray(cut[label]).reshape(summand.shape))) is Covector, f"{where}: summand {label!r} of the dual does not mint a Covector")
        if __debug__:
            with pytest.raises(TypeError, match=rf"^{leaf.__name__} requires the "):
                _field(leaf, dual)
            refused += 1
        else:
            _require(_field(leaf, dual).space == dual, f"{where}: under -O the stripped door's construction is not on the dual")
            accepted += 1
    _require((refused, accepted) == ((len(pairs), 0) if __debug__ else (0, len(pairs))), f"the dual half read {refused} refusals and {accepted} acceptances of {len(pairs)}")
    for name, leaf, space in pairs:
        field = _field(leaf, space)
        where = f"{leaf.__name__} on {name}"
        _require(tuple(field.summand_labels) == tuple(space.summand_labels), f"{where}: summand_labels differ from the space's")
        blocks = tuple(field.blocks)
        _require(len(blocks) == len(space.summands), f"{where}: {len(blocks)} blocks for {len(space.summands)} summands")
        for (label, summand), block in zip(space.summands, blocks):
            expected = type(summand.member(field.face_view(label)))
            _require(type(block) is expected, f"{where}: block {label!r} is {type(block).__name__}, the summand mints {expected.__name__}")
            _require(block.space == summand, f"{where}: block {label!r} is not on the face summand")
        _require(is_composite_element(field), f"{where}: not a composite element")
        again = field.with_blocks(blocks)
        _require(again is not field and type(again) is type(field) and again.space == space and fp.same_bytes(again.values, field.values), f"{where}: with_blocks(blocks) is not the same field rebuilt")
        with pytest.raises(ValueError):
            field.with_blocks(blocks[:-1])
        with pytest.raises(ValueError):
            field.with_blocks(blocks + blocks[:1])


def test_a_block_is_the_view_of_its_summand() -> None:
    """B2. On a primal space, every block shares memory with the field (the summand's ``member`` returns the view without a copy); writing through a block changes the field and leaves the other blocks' bytes; ``block(key).values`` equals ``face_view(key)``;
    an unknown key raises ``KeyError`` naming the faces; the keys of ``block`` are exactly ``summand_labels``, and ``blocks`` is the tuple of ``block(label)`` in label order (the specification's B2 mutation, blocks built from labels shifted by one, reddens here and in B1)."""
    for name, leaf, space in _pairs():
        field = _field(leaf, space)
        where = f"{leaf.__name__} on {name}"
        labels = tuple(space.summand_labels)
        _require(tuple(b.space for b in field.blocks) == tuple(space.summand(l) for l in labels), f"{where}: ``blocks`` is not the tuple of the faces' elements in label order")
        for label in labels:
            block = field.block(label)
            _require(np.shares_memory(block.values, field.values), f"{where}: block {label!r} does not share memory with the field")
            _require(fp.same_bytes(block.values, field.face_view(label)), f"{where}: block {label!r} differs from face_view")
        copy = _field(leaf, space)
        first = labels[0]
        others = {l: np.array(copy.face_view(l)) for l in labels[1:]}
        before = np.array(copy.face_view(first))
        block = copy.block(first)
        block.values[...] = before + 1.0
        _require(np.array_equal(np.asarray(copy.face_view(first)), before + 1.0), f"{where}: writing through block {first!r} did not reach the field")
        _require(all(fp.same_bytes(copy.face_view(l), v) for l, v in others.items()), f"{where}: writing through block {first!r} moved another face")
        with pytest.raises(KeyError) as raised:
            field.block("no-such-face")
        _require(all(str(l) in str(raised.value) for l in labels), f"{where}: the KeyError does not name the faces {labels}")


def _kept(S: Any, image: Any) -> bool:
    return bool(image == S or image == S.dual())


@pytest.mark.verifies("spaces-direct-sum-carrier")
def test_the_carrier_follows_the_space() -> None:
    """B3, production half. Over the 40 face sums and their 40 all-slot duals the carrier is installed: ``has_zero`` and ``has_dual_zero`` hold; on a primal ``zero()`` is the flux class on the space; on a dual ``zero()`` is a ``Covector`` on the space
    whose values are the zeros; for ``y`` of the carrier's own kind ``space.member(space.coordinates_of(y))`` has the coordinates, the space and the carrier's class (80 of 80). For the other roles on a primal space (the source/sink, the residual)
    coordinates and space round-trip and the minted class is the FLUX, the W3 role edge asserted as such; ``with_coordinates(y, coordinates_of(y))`` keeps the class and the bytes for every role."""
    from orpheus.numerics.space import Covector

    sums = fp.face_sums()
    _require(len(sums) == 40, f"the population holds {len(sums)} face sums, expected 40")
    for name, family, S in sums:
        flux = fp.flux_class(family)
        D = S.dual()
        n = int(S.n_coordinates)
        v = fp.packed_probe(n)
        for space, dual in ((S, False), (D, True)):
            where = f"{name}{' (dual)' if dual else ''}"
            _require(space.has_zero and space.has_dual_zero, f"{where}: the carrier is not installed")
            z = space.zero()
            expected = Covector if dual else flux
            _require(type(z) is expected and z.space == space, f"{where}: zero() is {type(z).__name__}, expected {expected.__name__}")
            if dual:
                _require(fp.same_bytes(z.values, np.zeros(n)), f"{where}: the dual zero is not the zeros")
            y = Covector(values=v, space=space) if dual else flux(values=v, space=space)
            back = space.member(space.coordinates_of(y))
            _require(fp.same_bytes(space.coordinates_of(y), v) and fp.same_bytes(np.asarray(space.coordinates_of(back)), v), f"{where}: the coordinates do not round-trip")
            _require(back.space == space and type(back) is expected, f"{where}: the round trip minted {type(back).__name__} on the wrong space")
        for role in fp.family_classes(family):
            y = role(values=v, space=S)
            back = S.member(S.coordinates_of(y))
            _require(back.space == S and fp.same_bytes(S.coordinates_of(back), v), f"{name}: {role.__name__} did not round-trip its coordinates and space")
            _require(type(back) is flux, f"{name}: member(coordinates_of({role.__name__})) minted {type(back).__name__}: the W3 role edge is the flux class")
            kept = S.with_coordinates(y, S.coordinates_of(y))
            _require(type(kept) is role and fp.same_bytes(kept.values, y.values), f"{name}: with_coordinates did not keep {role.__name__} and its bytes")


# The six images of a sum other than itself are spelled once, in the numerics gate (a census of the carrier law shares one body on toy sums and on the face sums).
from tests.gates.numerics.w1.test_carrier_protocol import _images as _derived  # noqa: E402


@pytest.mark.verifies("spaces-direct-sum-carrier")
def test_the_carrier_is_kept_on_the_face_sums_images_the_law_says() -> None:
    """B4, production half. Over the 280 spaces (the sum and its 6 images, for each of the 40 sums) ``has_zero`` holds exactly where the image equals the sum or its all-slot dual, a ``with_summand`` landing on the dual is the memoised dual, and every other
    image refuses ``zero()`` and ``member()`` with ``RuntimeError``; the census (88 of 280 keep it, 192 refuse) is reported in a failure message and is not the assertion. ``S.dual(on=all) is S.dual()`` on the 40 sums, and the tensor control over every face summand."""
    keeps = refuses = 0
    kinds: collections.Counter[str] = collections.Counter()
    for name, family, S in fp.face_sums():
        _require(S.dual(on=S.factor_labels()) is S.dual(), f"{name}: dual(on=all) is not the memoised dual")
        for label, summand in S.summands:
            _require(summand.dual(on=summand.factor_labels()) is summand.dual() and summand.riesz(on=frozenset()) is summand, f"{name}.{label}: the tensor settle is not the identity on all/none")
        for kind, image in _derived(S).items():
            if image is None:
                continue
            kept = _kept(S, image)
            _require(image.has_zero == kept, f"{name} {kind}: has_zero is {image.has_zero}, the image keeps the carrier: {kept}")
            if kept:
                keeps += 1
                kinds[kind] += 1
                if image == S.dual():
                    _require(image is S.dual(), f"{name} {kind}: an image equal to the dual is not the memoised dual")
                _require(image.zero().space == image, f"{name} {kind}: zero() is not on the image")
            else:
                refuses += 1
                with pytest.raises(RuntimeError, match="zero-element factory"):
                    image.zero()
                with pytest.raises(RuntimeError, match="zero-element factory"):
                    image.member(np.zeros(image.n_coordinates))
    census = f"{keeps} keep it, {refuses} refuse ({sorted(kinds.items())}), the base 40 and the dual 40 not counted"
    _require(keeps > 0 and refuses > 0 and kinds["dual"] == 40 and kinds["with_summand"] >= 1, f"the cells of the law are empty: {census}")


def test_the_sum_mints_through_one_call() -> None:
    """B5, production leg. A full field mints through its ``composite_mint`` and a face sum through its class, both by ONE call ``carrier.member(values=, space=)``: a recording spec wrapped around each installed mint reads the same keyword names."""
    from orpheus.numerics.space import CarrierSpec
    from orpheus.transport.full_field import FullField
    from tests.gates.cross_method.w1 import _fixtures as fx

    problem, _ = fx.sn_problem("slab", 1)
    seen: list[tuple[str, ...]] = []

    def recording(mint: Any) -> Any:
        def call(**kw: Any) -> Any:
            seen.append(tuple(sorted(kw)))
            return mint(**kw)
        return call

    for space in (problem.full_field_space, problem.angular_trace):
        K = space.with_carrier(CarrierSpec(member=recording(space.carrier.member), dual_member=space.carrier.dual_member))
        x = K.zero()
        _require(x.space == K, f"{type(x).__name__} was not minted on the minting space")
        K.member(np.zeros(K.n_coordinates))
    _require(seen == [("space", "values")] * 4, f"the sums did not mint through the one keyword call: {seen}")
    _require(isinstance(problem.full_field_space.zero(), FullField), "the full field's mint did not return a FullField")


@contextlib.contextmanager
def _patched(cls: Any, name: str, replacement: Any) -> Iterator[None]:
    """Install ``replacement`` as ``cls.<name>`` and leave the class exactly as it was found. An attribute the class INHERITS is deleted on exit and not re-assigned: re-assigning it leaves an own attribute that shadows the base's, so a
    later patch of the base (the spy of ``test_production_pairs_typed_members.py`` patches ``FunctionSpace.coordinates_of``, which ``TensorSpace`` inherits) never reaches the subclass."""
    own = name in vars(cls)
    prior = vars(cls).get(name)
    setattr(cls, name, replacement)
    try:
        yield
    finally:
        if own:
            setattr(cls, name, prior)
        else:
            delattr(cls, name)


def _decisions() -> collections.Counter[tuple[str, str]]:
    from orpheus.numerics import direct_sum as ds

    cells: collections.Counter[tuple[str, str]] = collections.Counter()
    original = ds.DirectSumSpace._blocks_of

    def spy(self: Any, x: Any, verb: str) -> Any:
        out = original(self, x, verb)
        for (_, s), b in zip(self.summands, out):
            composite = hasattr(b, "blocks") and hasattr(b, "with_blocks")
            cells[("composite" if composite else "leaf", "sum" if isinstance(s, ds.DirectSumSpace) else "tensor")] += 1
        return out

    with _patched(ds.DirectSumSpace, "_blocks_of", spy):
        for _, space in dsp.composites():
            v = snap._probe_vector(int(space.n_coordinates))
            completion = space.euclidean()  # the pairing is the completion's: the element is minted on it
            x = completion.member(v)
            completion.inner_product(x, x)  # the pairing reads every block and rebuilds none, so a mutated block form reaches the assertion below and is not refused by a rebuild first
    return cells


def test_no_leaf_block_sits_on_a_sum_summand() -> None:
    """B7. (a) (a census of the decisions of the pairing, which reaches its assertion under a mutation of ``_blocks_of`` that hands a leaf to a sum summand; the closure that a leaf cannot be built there is (b)) A spy on ``_blocks_of`` (not on ``_block_forms``: its flag is derived from the summand after the unit) classifies each (block, summand) by the BLOCK's own protocol: the cell leaf-on-sum and the cell composite-on-tensor read 0, the
    controls leaf-on-tensor and composite-on-sum read nonzero. (b) The state the unit retires is closed at construction: a plain ``Member`` put in a slot whose summand is a sum is refused (``TypeError``) on 45 of 45 such slots of the 33 composites."""
    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.space import Member

    cells = _decisions()
    _require(cells[("leaf", "tensor")] > 0 and cells[("composite", "sum")] > 0, f"the controls read {dict(cells)}")
    _require(cells[("leaf", "sum")] == 0, f"{cells[('leaf', 'sum')]} leaf blocks sit on a sum summand ({dict(cells)})")
    _require(cells[("composite", "tensor")] == 0, f"{cells[('composite', 'tensor')]} composite blocks sit on a tensor summand ({dict(cells)})")
    slots = 0
    for name, space in dsp.composites():
        x = space.member(np.linspace(0.1, 1.0, int(space.n_coordinates)))
        for i, (label, s) in enumerate(space.summands):
            if not isinstance(s, DirectSumSpace):
                continue
            blocks = list(x.blocks)
            blocks[i] = Member(values=np.asarray(s.coordinates_of(blocks[i])).copy(), space=s)
            slots += 1
            with pytest.raises(TypeError):
                x.with_blocks(tuple(blocks))
    _require(slots == 45, f"the population holds {slots} sum-summand slots, expected 45")


def _timed_fields() -> list[tuple[str, Any, Any]]:
    from tests.gates.cross_method.w1 import _fixtures as fx

    out = []
    for kind in fx.SN_KINDS:
        for ng in fx.GROUPS:
            problem, _ = fx.sn_problem(kind, ng)
            space, timed = pop._timed_pair(problem)
            out.append((f"{snap.sn_fixture_name(kind, ng)}.timed", space, timed))
    return out


def _pairs_for_pairing() -> list[tuple[str, Any, Any, Any, Any, Any]]:
    """``(name, space, x, y, cx, cy)``: the 33 composites with the record's two members, and the timed full fields paired with themselves."""
    out = []
    for name, space in dsp.composites():
        n = int(space.n_coordinates)
        x = space.member(snap._probe_vector(n))
        y = space.member(np.random.default_rng(pop._SECOND_SEED).standard_normal(n))
        out.append((name, space, x, y, np.asarray(x.to_flat()), np.asarray(y.to_flat())))
    for name, space, timed in _timed_fields():
        cx = np.asarray(timed.to_flat())
        out.append((name, space, timed, timed, cx, cx))
    return out


@pytest.mark.verifies("spaces-direct-sum-pairing")
@pytest.mark.verifies("spaces-direct-sum-pairing-bound")
def test_the_pairing_is_the_packed_hand_statement_within_the_cause() -> None:
    """B8. Over the 33 composites and the timed full fields, for the typed pairing and the bare-coordinates pairing, primal, dual and ``norm``: ``abs(live - hand) <= 2 n eps sum|terms|`` with ``hand`` the packed ``np.sum`` of
    ``apply_metric(cx) * cy`` (R10: independent of the pairing's body, a per-summand hand loop would copy it). Non-vacuity: the hand sum differs in bytes from the live pairing on at least one pair, so the instrument can tell the two associations apart."""
    differ = checked = 0
    for name, space, x, y, cx, cy in _pairs_for_pairing():
        for tag, sp in (("primal", space), ("dual", space.dual())):
            if tag == "dual" and name.endswith(".timed"):
                continue
            spc = sp.euclidean()  # the pairing is the completion's; the typed elements are minted on it (ladder e)
            legs = (("bare", cx, cy),) if name.endswith(".timed") or tag == "dual" else (("typed", spc.member(cx), spc.member(cy)), ("bare", cx, cy))  # the space of a timed field and the dual of a composite carry no member factory to mint on
            for how, a, b in legs:
                live = spc.inner_product(a, b)
                _require(fp.within_the_cause(sp, live, cx, cy), f"{name} {tag} {how}: |live - hand| exceeds the bound of the cause ({live!r} against {fp.hand_pairing(sp, cx, cy)[0]!r})")
                checked += 1
                differ += float(live).hex() != fp.hand_pairing(sp, cx, cy)[0].hex()
        if x is y or name.endswith(".timed"):
            continue
        sc = space.euclidean()
        for how, a, c in (("typed", sc.member(cx), cx), ("bare", cx, cx)):
            _require(fp.norm_within_the_cause(space, sc.norm(a), c), f"{name} norm {how}: outside the bound of the cause")
    _require(checked >= 3 * 33, f"only {checked} pairings were read")  # per composite: primal typed and bare, dual bare (the dual completion of a composite mints no typed element)
    _require(differ >= 1, "the hand statement equals the live pairing in bytes on every pair: the instrument cannot tell two associations apart")


def test_a_bare_array_goes_through_the_one_body() -> None:
    """B9. On the 33 composites the bare-array ``inner_product`` and ``norm`` equal the typed pairing of the members of the same coordinates in bytes (the bare door has no second arm), and ``apply_metric`` of the bare array equals the
    typed ``apply_metric(member(v)).to_flat()`` in bytes."""
    for name, space in dsp.composites():
        v = snap._probe_vector(int(space.n_coordinates))
        x = space.member(v)
        completion = space.euclidean()  # the pairing and the norm are the completion's; the typed element is minted on it
        xc = completion.member(v)
        _require(fp.same_bytes(np.array([completion.inner_product(v, v)]), np.array([completion.inner_product(xc, xc)])), f"{name}: the bare inner_product differs from the typed one in bytes")
        _require(fp.same_bytes(np.array([completion.norm(v)]), np.array([completion.norm(xc)])), f"{name}: the bare norm differs from the typed one in bytes")
        _require(fp.same_bytes(np.asarray(space.apply_metric(v)), np.asarray(space.apply_metric(x).to_flat())), f"{name}: the bare apply_metric differs from the typed one in bytes")


def test_a_block_of_one_face_is_refused_at_another_faces_covector() -> None:
    """B11. Over the 25 fixtures' angular traces, for every ordered pair ``(a, b)`` of distinct faces with equal shapes, the covector of the face ``b`` refuses the block of the face ``a`` (``ValueError``): 130 of 130 ordered pairs;
    controls: the covector accepts its own face's block (74 of 74, every face of the 25 traces). At the sum's own door there is NO refusal: ``with_blocks`` with two equal-shape faces' blocks exchanged is accepted (ON10-5 F), asserted as the declared edge."""
    from orpheus.numerics.space import Covector
    from orpheus.transport.fields.angular_boundary_flux import AngularBoundaryFlux

    refused = pairs = accepted_own = own = exchanged = 0
    for name, trace in fp.angular_traces():
        field = AngularBoundaryFlux(values=fp.packed_probe(int(trace.n_coordinates)), space=trace)
        done_exchange = False
        for a, sa in trace.summands:
            for b, sb in trace.summands:
                cov = Covector(values=np.ones(sb.shape), space=sb.dual())
                if a == b:
                    own += 1
                    accepted_own += isinstance(cov.evaluate(field.block(b)), float)
                    continue
                if tuple(sa.shape) != tuple(sb.shape):
                    continue
                pairs += 1
                with pytest.raises(ValueError, match="is not a member of"):
                    cov.evaluate(field.block(a))
                refused += 1
                if not done_exchange:
                    labels = list(trace.summand_labels)
                    swapped = list(field.blocks)
                    swapped[labels.index(a)], swapped[labels.index(b)] = swapped[labels.index(b)], swapped[labels.index(a)]
                    moved = field.with_blocks(tuple(swapped))
                    _require(fp.same_bytes(moved.face_view(a), field.face_view(b)) and fp.same_bytes(moved.face_view(b), field.face_view(a)), f"{name}: the exchanged blocks were not packed positionally")
                    exchanged += 1
                    done_exchange = True
    _require(pairs == 130 and refused == 130, f"{refused} of {pairs} ordered equal-shape pairs refused, expected 130 of 130")
    _require(own == 74 and accepted_own == 74, f"{accepted_own} of {own} own-face blocks accepted, expected 74 of 74")
    _require(exchanged >= 1, "no exchange of blocks was read")


def _verbs_of(space: Any, x: Any) -> dict[str, Any]:
    return {
        "apply_metric": lambda: space.apply_metric(x),
        "apply_inverse_metric": lambda: space.apply_inverse_metric(x),
        "inner_product": lambda: space.euclidean().inner_product(x, x),  # the pairing and the norm are the completion's (the energy slots are formless)
        "norm": lambda: space.euclidean().norm(x),
    }


#: How the foreign probes of B12 (a) are minted, per kind (4 verbs per case): the dual and its completion mint their own element (a ``Covector``) on 40 of 40 sums; the Riesz image and its completion mint none, and the family's door admits
#: the flux class there on 37 of 40 (the angular and the radial sums; the hemispheric door refuses the scalar trace's image), the 3 others take a plain ``Member``. The counts do not depend on ``__debug__``: the door is asked as a predicate.
FOREIGN_MINTS = {"the space's own member": 4 * 40, "a face field": 4 * 37, "a plain Member": 4 * 3}


def _foreign_probe(on: Any, leaf: type, door: Callable[[Any], bool], minted: collections.Counter[str]) -> Any:
    """An element of the foreign space ``on``: minted through the space (ruling O794-U2) where it has a carrier (its own ``member``); a Riesz image has none, so there the probe is minted by class: the family's flux class where the family's door admits ``on`` (a face field: a composite
    ``Member``, admitted by the sum's door through the composite arm); else a plain ``Member`` on ``on`` (admitted through the coordinate arm). The predicate decides, never ``__debug__``, so the population is the same in both interpreters."""
    from orpheus.numerics.space import Member

    values = fp.packed_probe(int(on.n_coordinates))
    if on.has_zero:
        minted["the space's own member"] += 1
        return on.member(values)
    if door(on):
        minted["a face field"] += 1
        return leaf(values=values, space=on)
    minted["a plain Member"] += 1
    return Member(values=values, space=on)


def test_a_member_on_another_space_is_refused_and_a_composite_is_admitted() -> None:
    """B12 (the amendment of EL 1, sized). The base refused a face field (a ``Member``) handed to a sum whose space it is not on, by the identity leg, and admitted a composite on another space (the hole the ``#666`` tag of ``_blocks_of`` marks, which the
    adjoint walks through: the raising leg is the leg at the partner, which lowers there on a composite of the primal space); the tip keeps that population and no larger. (a) An element of another space, the DUAL of a face sum or a Riesz image of its first
    formed slot (or, for the completion verbs, the completion of either), is refused (``ValueError``, ``is not a member of``) by ``apply_metric``, ``apply_inverse_metric``, ``inner_product`` and ``norm`` of the sum, on the 40 face sums (40 dual cases and 40 Riesz cases).
    The probe is minted through the foreign space where it has a carrier (``_foreign_probe``, ruling O794-U2; a Riesz image has none, and is minted by class): until N12 it was the family's flux class on every foreign space, which the one door law refuses on a dual (the dual's member is a ``Covector``); the composite
    arm of the sum's door (a face field) and its coordinate arm (a ``Covector``, a plain ``Member``) each keep a population (``FOREIGN_MINTS``). (b) The adjoint's call, the DUAL sum applied
    to a composite of the primal space, is admitted on 33 of 33 composites by the four verbs, and the face-field blocks it hands down to the dual trace sum (a mismatched ``Member`` that is NOT refused) number more than 0: the exemption is the composite and its blocks, nothing else.
    (c) The source holds that call: the leg of ``numerics/operator.py`` lowers through its pair, and the whole arm of ``numerics/identification.py`` lowers by ``apply_metric``."""
    from pathlib import Path

    from orpheus.numerics.space import Member

    dual_cases = riesz_cases = 0
    minted: collections.Counter[str] = collections.Counter()
    refused: collections.Counter[str] = collections.Counter()
    admitted_own: collections.Counter[str] = collections.Counter()
    for name, family, space in fp.face_sums():
        leaf = fp.flux_class(family)
        others = [("dual", space.dual())]
        try:
            others.append(("riesz", space.riesz(on=frozenset(sorted(space.summands[0][1].formed_labels)[:1]))))
        except (ValueError, RuntimeError, TypeError, NotImplementedError, AttributeError):
            pass
        for tag, other in others:
            if other == space:
                continue
            home = other.euclidean()  # the pairing and the norm are the completion's: their foreign probe is minted on the completion of the other space; the metric verbs act on the sum itself, so their foreign probe is a member of the other space
            probes = {"apply_metric": other, "apply_inverse_metric": other, "inner_product": home, "norm": home}
            for verb, on in probes.items():
                x = _foreign_probe(on, leaf, _door(family), minted)
                with pytest.raises(ValueError, match="is not a member of"):
                    _verbs_of(space, x)[verb]()
                refused[verb] += 1
            dual_cases += tag == "dual"
            riesz_cases += tag == "riesz"
        own = space.euclidean()  # the control: a probe on the completion's OWN space is admitted by the two completion verbs (the leg that tells another space from this one)
        mine = leaf(values=fp.packed_probe(int(own.n_coordinates)), space=own)
        for verb, call in _verbs_of(space, mine).items():
            if verb in ("inner_product", "norm"):
                call()
                admitted_own[verb] += 1
    _require(dual_cases == 40 and riesz_cases >= 40, f"the population holds {dual_cases} dual and {riesz_cases} Riesz cases")
    cases = dual_cases + riesz_cases
    _require(all(refused[v] == cases for v in ("apply_metric", "apply_inverse_metric", "inner_product", "norm")), f"refused per verb {dict(refused)} of {cases} foreign probes")
    _require(admitted_own == {"inner_product": 40, "norm": 40}, f"the completion's own probe was admitted {dict(admitted_own)} (40 face sums, 2 completion verbs)")
    _require(dict(minted) == FOREIGN_MINTS, f"the foreign probes were minted {dict(minted)}, expected {FOREIGN_MINTS}: each branch of the door (the composite member and the coordinates) needs its own population")
    admitted = nested = 0
    from orpheus.numerics import direct_sum as ds

    original = ds.DirectSumSpace._cut_composite

    def spy(self: Any, x: Any, verb: str) -> Any:
        nonlocal nested
        if isinstance(x, Member) and x.space != self:
            nested += 1  # a mismatched Member reaches the typed cut only without passing the door: a block a composite handed down
        return original(self, x, verb)

    through_the_adjoint = 0
    with _patched(ds.DirectSumSpace, "_cut_composite", spy):
        for name, space in dsp.composites():
            x = space.member(snap._probe_vector(int(space.n_coordinates)))
            if space.dual() == space:
                continue
            for verb, call in _verbs_of(space.dual(), x).items():
                call()
            before = nested
            RieszLeg(WHOLE.at(space.dual())).apply(x)  # the adjoint's own call of the dual sum: the raising leg of the identification, which is the leg at the dual
            through_the_adjoint += nested - before
            admitted += 1
    _require(admitted == 33, f"the dual sum was applied to {admitted} of 33 composites")
    _require(nested > 0, "no mismatched face-field block was handed down to a summand that is a sum: the exemption population is empty")
    _require(through_the_adjoint > 0, "no mismatched face-field block was handed down THROUGH the adjoint's raising leg: the exemption's reach through the adjoint is empty")
    numerics = Path(__file__).resolve().parents[4] / "orpheus" / "numerics"
    _require((numerics / "operator.py").read_text().count("return self.riesz_pair.lower(x)") == 1 and "return space.apply_metric(x)" in (numerics / "identification.py").read_text(),
             "the source no longer holds the adjoint's call of the dual sum (the leg lowers through its pair; the whole arm lowers by apply_metric)")


def test_a_covector_in_is_a_covector_out() -> None:
    """B13 (the amendment of EL 2). On the DUAL of each of the 40 face sums, whose zero is a ``Covector`` of the flat chart (and, on the primal sum, for a plain ``Member`` of the flat chart: no production or test read the array it returned, the six directories read 0 callers), ``apply_metric`` and ``apply_inverse_metric`` of a ``Covector`` return a ``Covector`` on the same space with the bytes the bare
    array would have (never a bare array when a typed element came in), and ``inner_product`` and ``norm`` of it are floats equal to the bare door's. The primal sum's ``apply_metric`` of a face field returns the same class (the kind in is the kind out)."""
    from orpheus.numerics.space import Covector, Member

    n = 0
    for name, family, space in fp.face_sums():
        dual = space.dual()
        z = dual.member(fp.packed_probe(int(dual.n_coordinates)))
        _require(type(z) is Covector, f"{name}: the dual's member is {type(z).__name__}")
        for verb in ("apply_metric", "apply_inverse_metric"):
            out = getattr(dual, verb)(z)
            _require(type(out) is Covector and out.space == dual, f"{name}.{verb}: a Covector in came back as {type(out).__name__}")
            _require(fp.same_bytes(out.values, getattr(dual, verb)(np.asarray(z.values))), f"{name}.{verb}: the Covector's bytes differ from the bare array's")
        plain = Member(values=fp.packed_probe(int(space.n_coordinates)), space=space)
        for verb in ("apply_metric", "apply_inverse_metric"):
            out = getattr(space, verb)(plain)
            _require(type(out) is Member and out.space == space, f"{name}.{verb}: a plain Member in came back as {type(out).__name__}")
            _require(fp.same_bytes(out.values, getattr(space, verb)(np.asarray(plain.values))), f"{name}.{verb}: the Member's bytes differ from the bare array's")
        dc = dual.euclidean()  # the pairing is the completion's (ladder e)
        zc = dc.member(np.asarray(z.values))
        _require(dc.inner_product(zc, zc) == dc.inner_product(np.asarray(z.values), np.asarray(z.values)), f"{name}: inner_product of a Covector differs from the bare door's")
        flux = space.member(fp.packed_probe(int(space.n_coordinates)))
        _require(type(space.apply_metric(flux)) is type(flux), f"{name}: apply_metric of a flux is not the flux's class")
        n += 1
    _require(n == 40, f"the population holds {n} face sums")


def test_the_kind_question_does_not_mint_the_blocks() -> None:
    """B14 (the amendment of EL 3). The kind question of a sum is answered from what the element's type declares, without evaluating ``blocks`` (a property that builds every face block), and each verb call reads the blocks of its argument once: a
    typed ``inner_product`` of two face fields evaluates ``blocks`` exactly once per argument (the count is taken by a counting subclass of each leaf), and ``is_composite_element`` of a face field evaluates it 0 times, on the 40 face sums."""
    from orpheus.numerics.space import is_composite_element

    n = 0
    for name, family, space in fp.face_sums():
        leaf = fp.flux_class(family)
        reads = {"n": 0}

        class Counting(leaf):  # type: ignore[misc, valid-type]
            @property
            def blocks(self) -> Any:
                reads["n"] += 1
                return super().blocks

        x = Counting(values=fp.packed_probe(int(space.n_coordinates)), space=space)
        reads["n"] = 0
        _require(is_composite_element(x), f"{name}: the counting field is not a composite element")
        _require(reads["n"] == 0, f"{name}: the kind question evaluated blocks {reads['n']} times")
        completion = space.euclidean()
        xc = Counting(values=fp.packed_probe(int(space.n_coordinates)), space=completion)  # minted on the completion, whose pairing it is
        reads["n"] = 0
        completion.inner_product(xc, xc)
        _require(reads["n"] == 2, f"{name}: a typed pairing evaluated blocks {reads['n']} times, expected once per argument")
        reads["n"] = 0
        space.apply_metric(x)
        _require(reads["n"] == 1, f"{name}: apply_metric evaluated blocks {reads['n']} times, expected once")
        n += 1
    _require(n == 40, f"the population holds {n} face sums")


def test_the_public_verbs_take_no_bypass_and_a_nested_face_field_is_as_at_the_base() -> None:
    """B15 (the amendment of the verify pass). Admission happens once, at the door of each public verb, and no caller can ask for an exemption: ``apply_metric``, ``apply_inverse_metric``, ``inner_product`` and ``norm`` of a sum take exactly the arguments
    of the abstract verb (a signature read, with the parameter names of the base: ``x`` and ``(x, y)``). A face field on ANOTHER space than the trace, nested BY HAND as the trace block of a well-spaced full field, is admitted by the four verbs, as at the base
    (the hole of the ``#666`` tag: a composite and its blocks are admitted by arity and label), on the full fields of the box and the slab. The other space is the Riesz image of the trace's angular slot, whose door admits the flux class in both
    interpreters, and it differs from the trace summand each verb hands the block to (the trace, and for the completion verbs the trace's completion), so the admission is of a mismatched block and not of a member.

    Until N12 the nested face field was on the DUAL of the trace, which the one door law refuses (ruling O794-U2): in the plain interpreter that construction is asserted refused with the door's message; under ``-O`` the door is stripped,
    and the dual spelling is read as at the base (constructed, nested, admitted by the four verbs: the declared edge of the user's standing ruling of 2026-10-30)."""
    import dataclasses
    import inspect

    from orpheus.numerics.direct_sum import DirectSumSpace
    from orpheus.numerics.trace import is_angular_trace

    expected = {"apply_metric": ["self", "x"], "apply_inverse_metric": ["self", "x"], "inner_product": ["self", "x", "y"], "norm": ["self", "x"]}
    for verb, names in expected.items():
        got = list(inspect.signature(getattr(DirectSumSpace, verb)).parameters)
        _require(got == names, f"DirectSumSpace.{verb} takes {got}, expected {names}")
    n = 0
    from tests.gates.cross_method.w1 import _fixtures as fx

    for kind in ("box", "slab"):
        problem, _ = fx.sn_problem(kind, 1)
        space = problem.full_field_space
        x = space.member(snap._probe_vector(int(space.n_coordinates)))
        trace = problem.angular_trace
        flux = fp.flux_class("angular")
        values = fp.packed_probe(int(trace.n_coordinates))
        image = trace.riesz(on=frozenset(sorted(trace.summands[0][1].formed_labels)[:1]))
        _require(is_angular_trace(image), f"{kind}: the door does not admit the flux class on the Riesz image of the trace")
        bad = flux(values=values, space=image)
        handed = {"apply_metric": trace, "apply_inverse_metric": trace, "inner_product": dict(space.euclidean().summands)["trace"], "norm": dict(space.euclidean().summands)["trace"]}
        nested = dataclasses.replace(x, boundary=bad)
        for verb, call in _verbs_of(space, nested).items():
            _require(bad.space != handed[verb], f"{kind}.{verb}: the nested block is on the summand it is handed to, so its admission reads nothing")
            call()
        if __debug__:
            with pytest.raises(TypeError, match=rf"^{flux.__name__} requires the "):
                flux(values=values, space=trace.dual())
        else:
            stripped = dataclasses.replace(x, boundary=flux(values=values, space=trace.dual()))
            for verb, call in _verbs_of(space, stripped).items():
                call()
        n += 1
    _require(n == 2, f"the population holds {n} full fields")


def test_each_argument_is_admitted_once_at_the_door() -> None:
    """B16 (the amendment of the verify of Amendment 3). The space's membership door, ``coordinates_of``, runs ONCE per argument of ``apply_metric``, ``apply_inverse_metric``, ``inner_product`` (once for each of its two
    arguments) and ``norm`` (once: the sum cuts the argument once and pairs the cut with itself), for a face field, a ``Covector`` and a plain ``Member``, on the 40 face sums (the ``Covector`` on the dual). First red: at the commit that admitted at the door and
    again in the body, a ``Covector`` or a plain ``Member`` read 2 per ``apply_metric`` and 4 per ``inner_product``."""
    from orpheus.numerics import direct_sum as ds
    from orpheus.numerics.space import Member

    original = ds.DirectSumSpace.coordinates_of
    count = 0

    def spy(self: Any, x: Any) -> Any:
        nonlocal count
        count += 1
        return original(self, x)

    cases = 0
    with _patched(ds.DirectSumSpace, "coordinates_of", spy):
        for name, family, space in fp.face_sums():
            dual = space.dual()
            probes = (
                ("face field", space, space.member(fp.packed_probe(int(space.n_coordinates)))),
                ("covector", dual, dual.member(fp.packed_probe(int(dual.n_coordinates)))),
                ("plain member", space, Member(values=fp.packed_probe(int(space.n_coordinates)), space=space)),
            )
            for kind, on, x in probes:
                for verb, arity in (("apply_metric", 1), ("apply_inverse_metric", 1), ("inner_product", 2), ("norm", 1)):
                    count = 0
                    target, arg = on, x
                    if verb in ("inner_product", "norm"):  # the pairing and the norm are the completion's: the probe is minted on it (ladder e)
                        target = on.euclidean()
                        arg = Member(values=x.values, space=target) if kind == "plain member" else target.member(fp.packed_probe(int(target.n_coordinates)))
                    args = (arg,) * (2 if verb == "inner_product" else 1)
                    getattr(target, verb)(*args)
                    _require(count == arity, f"{name}.{verb} of a {kind}: the membership door ran {count} times, expected {arity}")
                    cases += 1
    _require(cases == 480, f"the population holds {cases} cases, expected 480")
    _require_tensor_arm_admits_once(original)


def _require_tensor_arm_admits_once(original: Any) -> None:
    """The tensor arm of B16: ``coordinates_of`` of a tensor space runs once per argument of ``inner_product`` and ``norm`` (a typed member and a bare array), on the leaves of the face sums."""
    from orpheus.numerics.space import TensorSpace

    base_door = TensorSpace.coordinates_of
    count = 0

    def spy(self: Any, x: Any) -> Any:
        nonlocal count
        count += 1
        return base_door(self, x)

    cases = 0
    with _patched(TensorSpace, "coordinates_of", spy):
        for name, family, space in fp.face_sums():
            for _, summand in space.summands:
                leaf = summand.euclidean()  # the pairing and the norm are the completion's: the probe is minted on it (ladder e)
                x = leaf.member(fp.packed_probe(int(leaf.n_coordinates)))
                for kind, arg in (("member", x), ("array", np.asarray(x.values))):
                    for verb, arity in (("inner_product", 2), ("norm", 1)):
                        count = 0
                        getattr(leaf, verb)(*((arg,) * arity))
                        _require(count == arity, f"{name} leaf.{verb} of a {kind}: the membership door ran {count} times, expected {arity}")
                        cases += 1
    _require(cases > 0, "the tensor arm's population is empty")


def test_a_block_that_is_no_carrier_is_refused_by_the_space() -> None:
    """B17 (the amendment of the verify of Amendment 4). A full field handed a trace block that is no carrier of blocks (a plain ``Member`` on the trace, a ``Member`` on its dual, a ``Covector`` on its dual) is refused by the four
    verbs with the space's own ``ValueError`` naming the summand (``is not a member of``), never an ``AttributeError`` that escapes; a face field in the same place is admitted (the control). First red at 9743e826a:
    ``AttributeError`` escapes."""
    import dataclasses

    from orpheus.numerics.space import Covector, Member
    from tests.gates.cross_method.w1 import _fixtures as fx

    @dataclasses.dataclass(frozen=True)
    class Double:
        blocks: tuple
        summand_labels: tuple
        space: Any

        def with_blocks(self, blocks: Any) -> "Double":
            return dataclasses.replace(self, blocks=tuple(blocks))

    problem, _ = fx.sn_problem("box", 1)
    full0 = problem.full_field_space
    fullc = full0.euclidean()  # the pairing and the norm are the completion's (ladder e): their element is minted on it
    for target, verbs in ((full0, ("apply_metric", "apply_inverse_metric")), (fullc, ("inner_product", "norm"))):
        trace = [s for _, s in target.summands if s == problem.angular_trace or s == problem.angular_trace.euclidean()][0]
        index = [k for k, (_, s) in enumerate(target.summands) if s == trace][0]
        good = list(target.member(fp.packed_probe(int(target.n_coordinates))).blocks)
        values = fp.packed_probe(int(trace.n_coordinates))
        kinds = {"plain": Member(values=values, space=trace), "dual member": Member(values=values, space=trace.dual()), "covector": Covector(values=values, space=trace.dual())}
        for tag, block in kinds.items():
            blocks = list(good)
            blocks[index] = block
            element = Double(tuple(blocks), tuple(target.summand_labels), target)
            for verb, call in _verbs_of(target, element).items():
                if verb not in verbs:
                    continue
                with pytest.raises(ValueError, match=r"the block of summand 'trace'.*is not a member of"):
                    call()
        control = list(good)
        for verb, call in _verbs_of(target, Double(tuple(control), tuple(target.summand_labels), target)).items():
            if verb in verbs:
                call()


def test_a_patch_of_an_inherited_attribute_leaves_no_shadow_on_the_subclass() -> None:
    """The spies of this file leave the classes as they found them. ``TensorSpace`` inherits ``coordinates_of`` from ``FunctionSpace``: re-assigning the inherited function after a spy leaves an own attribute that shadows the base, and a later patch of
    ``FunctionSpace.coordinates_of`` (the typed-member spy of ``test_production_pairs_typed_members.py``) never reaches the tensor arm, so that spy reads 0 calls. The control is the re-assignment itself."""
    from orpheus.numerics.space import TensorSpace

    assert "coordinates_of" not in vars(TensorSpace), "TensorSpace holds its own coordinates_of before the row: a test left a shadow"
    base = TensorSpace.coordinates_of
    with _patched(TensorSpace, "coordinates_of", lambda self, x: None):
        assert "coordinates_of" in vars(TensorSpace)
    assert "coordinates_of" not in vars(TensorSpace), "the patch left an own attribute on TensorSpace"
    TensorSpace.coordinates_of = base  # the re-assignment of the old restore
    try:
        assert "coordinates_of" in vars(TensorSpace), "control: re-assigning the inherited function creates the shadow"
    finally:
        del TensorSpace.coordinates_of
