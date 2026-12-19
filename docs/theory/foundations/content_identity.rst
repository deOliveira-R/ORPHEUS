.. _content-identity:

==========================================================
Content identity: one encoder for every value a key covers
==========================================================

Every value a reference question is posed from (the mixtures and the
``Materials`` declaration, the geometry with its face roles, the
mesh with its face roles) derives its equality and its hash from one
content digest. The digest is computed by one encoder,
:mod:`orpheus.values.content`, whose module docstring is the design
record; this section states the problem it solves, the canonical form
of each kind of value with its reason, the schema tag, the two
refusals, what the encoder replaced and the gates that hold it. It
landed as step 5 of the first phase of the reference-solution campaign
(#405), on 2026-10-02.

The axis of a function space uses the same encoder: an
:class:`~orpheus.numerics.axis.Axis` is a content-identity value whose
parts are the content of its stored index set and form (no generator is stored), and every derived space name is a digest
of its content (:ref:`spaces-identity-bridge`,
:ref:`spaces-generator-identity-exclusion`).

.. _content-identity-problem:

Why one content identity, and why it is the digest
--------------------------------------------------

The reference-solution cache of #405 stores the answer to a question
under a key computed from the question's content: the materials, the
geometry with its roles, and the discretisation. The key must have two
properties at once. Two values that are the same physics must give the
same key in every process and on every platform, or a stored answer is
never found again. Two values that differ in anything a consumer reads
must give different keys, or the cache serves one problem's answer to
another.

Python's ``hash`` has neither property across processes. The hash of a
``str`` or ``bytes`` is salted per interpreter (``PYTHONHASHSEED``), so
a tuple key built from them changes from one run to the next. `[M]` at
``1dc31163``, the hash of the 2-group mixture A of
``orpheus.derivations.common.xs_library`` (now
:mod:`orpheus.data.macro_xs.synthetic`) was 2365733758199073423 under
``PYTHONHASHSEED=1`` and -2362898479209405550 under ``PYTHONHASHSEED=2``
(the test-architect's probe, ``.claude/plans/reference_p1_spec.md``
§1.5, correction 7).

A per-type equality cannot provide the key either. Each type that
defines its own ``__eq__`` defines its own "same value", and a key folded
from several such types inherits every disagreement among them: one type
separates ``-0.0`` from ``+0.0`` and another does not, one admits NaN,
one compares by identity, one cannot be hashed. So there is one
definition of "the same content", the encoder, and every type's ``==``
and ``hash`` is derived from its digest (instrument doctrine X4, one
definition per quantity): equality and the cache key cannot drift
apart, because they are one computation.

.. dropdown:: What each type's equality was before the encoder (`[M]` at ``1dc31163``)
   :color: muted

   The explorer's census measured each type on the tree the step
   started from (``scratch/reference_architecture/p1step5/census.md``
   §2 and §4):

   * a ``Mixture`` compared its arrays by their bytes, so ``-0.0`` and
     ``+0.0`` gave two unequal mixtures, and so did one sparse matrix with
     and without an explicitly stored zero; a NaN cross section was
     admitted;
   * ``Materials`` compared by identity (``eq=False``: two declarations of
     the same mixtures were two values) and could not be pickled, because
     it held a read-only ``mappingproxy``, so no ``MaterialMesh`` could be
     pickled either;
   * a ``BC`` tag could not be hashed (its ``params`` was a ``dict``),
     that dict stayed mutable after construction (the shared constants
     ``BC.vacuum`` and the others included), its values were not checked
     (a ``str`` was admitted), and a NaN parameter made two equal-looking
     tags unequal;
   * a geometry holding a ``BC`` tag could not be hashed;
   * a ``FaceLaws`` compared equal to a plain ``dict`` of its items, and
     could not be hashed (``Mapping`` defines ``__eq__``, which removes the
     inherited hash);
   * a ``Mesh1D`` compared bitwise through a hand-written ``__eq__`` and
     could not be hashed;
   * a ``Mesh2D`` raised ``ValueError`` on ``==`` between any two distinct
     meshes (the generated ``__eq__`` compared arrays), aliased the
     caller's writeable arrays, and stored ``-0.0``;
   * ``VacuumInflow`` and ``ReflectiveBoundary`` hand-wrote ``__eq__`` and
     ``__hash__``.

.. _content-identity-forms:

The canonical forms, each with its reason
-----------------------------------------

:func:`~orpheus.values.content.encode` turns a value into bytes,
recursively. Every chunk carries a one-byte type tag and an 8-byte
length, so no two different values share a byte stream: the encoding is
injective on the values it admits, and ``("a", "b")`` and ``("ab",)``
cannot collide. :func:`~orpheus.values.content.content_digest` is the
blake2b digest of those bytes, 32 bytes (256 bits), wide enough that a
collision between two specifications is not a failure mode the cache
considers. The canonical form of each kind of value follows Python's
``==`` wherever ``==`` is defined on it, because that is the user's
ruling of 2026-10-02: the digest follows ``==``.

.. list-table:: The canonical forms
   :header-rows: 1
   :widths: 20 40 40

   * - Value
     - Canonical form
     - Reason
   * - real scalar (``bool``, ``int``, ``float``, the numpy real
       scalars)
     - one IEEE-754 double, little-endian; ``-0.0`` becomes ``+0.0``;
       NaN is refused (``ValueError``, naming the path to it); an
       integer of magnitude above :math:`2^{53}` is refused
     - ``True == 1 == 1.0`` in Python, so the breakpoints ``(0, 1)`` and
       ``(0.0, 1.0)`` are one geometry; ``-0.0 == 0.0``; NaN is
       not equal to itself, so a value holding it has no equality to
       encode; an integer beyond :math:`2^{53}` has no exact double, and
       ``==`` would separate it from the double it rounds to
   * - boolean, integer or real array
     - its shape, then its entries as canonical doubles (``-0.0``
       becomes ``+0.0``, NaN and wide integers refused, the width
       checked on the integers themselves so an unsigned 64-bit entry
       cannot wrap); a complex array, and any other dtype, is refused
     - ``np.array_equal`` already identifies an integer material map
       with its float twin: the dtype is storage, not content. Rounding
       a ``float64`` value to ``float32`` is a change of value, and
       moves the digest
   * - sparse matrix
     - the matrix in compressed sparse row form, with duplicate entries
       summed, explicitly stored zeros eliminated and indices sorted,
       then its shape, row pointers, column indices and values
     - a sparse matrix is the matrix, not its storage: an explicitly
       stored zero equals its absence, and ``int64`` indices equal
       ``int32`` ones. Its stored values are checked for NaN and width
       before the cast to doubles; a complex matrix is refused
   * - ``str``, ``bytes``, ``None``
     - their bytes (UTF-8 for a string), each kind with its own tag
     - ``"1"`` is not ``1`` and ``b"a"`` is not ``"a"``
   * - ``tuple`` and ``list``
     - their elements in order, under two different tags
     - ``(1,) != [1]`` in Python
   * - mapping
     - its (key, value) pairs, ordered by the encoded key
     - the order of insertion is not content, so two declarations in
       different orders are one value; a ``str`` key and an ``int`` key
       stay distinct
   * - ``set``, ``frozenset``
     - the encoded elements, sorted
     - iteration order is not content
   * - ``Enum`` member
     - its class's type name (the schema tag, below) and its member
       name (checked before the scalars, since an ``IntEnum`` member is
       an ``int``)
     - two enumerations with a member of one name are different values;
       ``CoordSystem.SPHERICAL`` is not the string ``"spherical"``
   * - a :class:`~orpheus.values.content.ContentIdentity` value, or
       a frozen dataclass whose own equality is by value (``eq=True``)
     - the schema tag (next section), then its parts in schema order:
       the dataclass fields with ``compare=True`` unless the class says
       otherwise
     - a value is its class's schema and its parts; a field declared
       ``field(compare=False)`` is not content, the one spelling of
       that (an axis's generator, a mesh's derived widths)
   * - a mutable part inside an object: a ``list``, a ``dict``, a
       ``set``, a writeable array, a sparse matrix with writeable arrays
     - refused with
       :class:`~orpheus.values.content.ContentlessError`
     - the part could change after its owner was keyed, under a cached
       digest; a ``tuple``, a ``frozenset``, a
       :class:`~orpheus.values.content.FrozenMapping` and a read-only
       array are admitted. A value handed to ``content_digest`` directly
       is not a part and is not held to this
   * - anything else
     - refused with
       :class:`~orpheus.values.content.ContentlessError`, naming the
       path from the root value
     - a function, a plain object, a dataclass compared by identity
       (``eq=False``), a mutable dataclass or an object array has no
       content a persistent key can carry

**One limitation, by design.** A key names a class by its type name
(the schema tag, below), so two classes defined under one name (inside
one function, on two calls; or two ``orpheus`` classes in two modules)
share it. A class defined inside a function is therefore not a
persistent type; nothing in the package defines one, and a gate holds
the package's nameable classes to distinct qualified names.

.. code-block:: python

   import pickle

   import numpy as np

   from orpheus.geometry import Domain, MirrorDeck, TranslationDeck
   from orpheus.values.content import ContentlessError, content_digest, encode
   from orpheus.values.scalars import parse_real

   # A real scalar is its value: the digest follows ==.
   assert encode(-0.0) == encode(0.0) and encode(True) == encode(1) == encode(1.0)

   # Containers keep the distinctions == keeps; a mapping's order is not content.
   assert encode((1,)) != encode([1])
   assert encode({"a": 1, "b": 2}) == encode({"b": 2, "a": 1})
   assert encode({"1": 0}) != encode({1: 0})

   # An array is its values on its shape; the dtype is storage.
   assert encode(np.array([1, 2])) == encode(np.array([1.0, 2.0]))
   assert encode(np.zeros((2, 1))) != encode(np.zeros((1, 2)))

   # NaN is refused where a value is made, naming the field.
   try:
       parse_real(float("nan"), "Domain.breakpoints[0]")
   except ValueError as err:
       assert "Domain.breakpoints[0]" in str(err) and "which is not a number" in str(err)
   else:
       raise AssertionError("a NaN was admitted")

   # A deck and a tag are two declarations; two decks carry no field and the class name tells them apart.
   assert MirrorDeck() != 1 and MirrorDeck() != TranslationDeck() and MirrorDeck() == MirrorDeck()
   assert encode(MirrorDeck()) != encode(TranslationDeck())

   # Two geometries built apart are one value, in every process.
   def shell():
       return Domain.sphere((0.25, 0.5, 1.0, 2.0), (0, 1, 0), outer=0, inner=1)

   a, b = shell(), shell()
   assert a is not b and a == b and hash(a) == hash(b)
   assert len(content_digest(a)) == 32
   assert pickle.loads(pickle.dumps(a)) == a
   # The roles are content: the same body with its two faces' tags swapped is another value.
   assert a != Domain.sphere((0.25, 0.5, 1.0, 2.0), (0, 1, 0), outer=1, inner=0)

   # Anything else has no content.
   try:
       encode(lambda x: x)
   except ContentlessError as err:
       assert "has no content identity" in str(err)
   else:
       raise AssertionError("a function was encoded")

`[M]` 2026-10-24, run in a worktree at the carve tip (the import
resolved to that tree's ``orpheus/__init__.py``): the block runs to its
last statement, and ``content_digest(shell())`` begins ``42c18f89``,
the pin of the fingerprint's hollow sphere
(:ref:`content-identity-gates`).

.. _content-identity-schema:

The schema tag: a key covers the class's schema
-----------------------------------------------

An object encodes as its schema tag followed by its parts. The tag is
the text ``<type name>|v<version>|<part names>``: the class's type name
(the rule below), its ``__content_version__`` (a class attribute, 1
unless the class raises it) and the names of its parts in order. `[M]`
2026-12-18 the tag of a ``Domain`` reads
``Domain|v1|quotient,regions,materials,roles`` and that of
a ``MirrorDeck`` reads ``MirrorDeck|v1|`` (``orpheus.values.content._schema_tag``,
called on each class). Adding,
removing, renaming or reordering a part, raising the version, and
renaming the class each change every digest of that class.

**A type's name inside a key is one rule** (layer DAG ruling 10,
2026-10-22). One helper, ``_type_name`` in
:mod:`orpheus.values.content`, spells it at all five places a key
names a type: the schema tag, an ``Enum`` member, and the exact
encoder's container, subclass and sparse tags (the exact encoder keys
the reference cache's memo arguments). A type whose module is
``orpheus`` or lies under it is named by its ``__qualname__`` alone; any
other type by ``module:qualname``.

* **An ``orpheus`` type is named without its module**, because a value's
  identity is its type and its parts, and the file its class is defined
  in is neither. Before the ruling every key carried the module, so
  every carve that re-homed a file between packages (the layer-DAG
  campaign moves whole modules) re-keyed every cached value holding its
  classes for no change in content: `[M]` qa measured relocating
  ``EmissionSpectrum``, an ``orpheus`` ``ndarray`` subclass, move its
  exact key while the schema tag alone had dropped the module. The
  price is that the qualified name is then the class's whole name in
  the key, so a gate holds the package's nameable classes to distinct
  qualified names.
* **A foreign type keeps its module**, because no gate can enumerate
  foreign types. Without it a foreign ``Enum`` or frozen dataclass
  sharing a qualified name with an ``orpheus`` one, in a memo argument,
  would share its key, and the cache could serve one call another's
  answer. The colon keeps the two spellings apart: a qualified name
  never holds one, so a nested ``orpheus`` name ``A.B`` cannot meet a
  foreign class ``B`` of a module ``A``.

``tests/gates/values/test_content_identity_relocation.py`` holds the
rule's first two parts, and ``tests/gates/test_content_identity_census.py``
its census over every package (moved to the ``tests/gates/`` root on
2026-10-26, layer DAG ruling 28):

* relocation: one source (a frozen dataclass, a ``ContentIdentity``
  subclass, an ``Enum``, a ``NamedTuple``, a ``str`` and an ``int``
  subclass, a scipy sparse subclass) imported as two modules under
  ``orpheus.`` encodes alike under ``encode``, ``content_digest`` and
  ``encode_exact``, with a field value, a part name, a version bump and
  an enum member as negative controls;
* foreign types: the same source imported as two modules outside
  ``orpheus`` keys apart, one row per kind;
* uniqueness: no two nameable ``orpheus`` classes share a qualified
  name. The population is every class of the 391 modules
  ``pkgutil.walk_packages`` imports under ``orpheus`` that some encoder
  names: a ``ContentIdentity`` subclass, an ``Enum``, a frozen
  dataclass, or a subclass of ``str``, ``bytes``, ``int``, ``float``,
  ``ndarray``, a builtin container (a ``NamedTuple`` included) or a
  scipy sparse base. `[M]` 2026-10-22: 447 such classes (334 frozen
  dataclasses, 62 ``ContentIdentity``, 18 ``Enum``, 33 builtin
  subclasses), 0 shared. Over all 697 ``orpheus`` classes 3 qualified
  names are shared (``DerivationError``, ``THParams``, ``THResult``,
  none nameable), which is the gate's positive control, beside a
  synthetic pair.

`[M]` 2026-10-22, the mutation battery, in-process and one site at a
time: putting the module back reds a row at each of the five sites;
taking it away reds a row at the schema tag, the ``Enum`` branch, the
subclass tag and the sparse tag. Taking it away at the container tag
alone reds nothing, and cannot: a container whose type is not its
builtin base also carries the subclass tag, which names the type again.

This implements the user's ruling of 2026-10-01 on #405: the cache key
covers the schema of every persisted class, so an entry written under an
older schema MISSES. The lookup computes the key under the current schema
and finds nothing, and the stale object is never read. A ``__setstate__``
refusal on each class was declined, because it adds a guard per class and
per carve, while a schema-covering key handles every class and every
future carve once.

**Pickling goes through the constructor.** A default unpickle restores an
object's fields without running its ``__post_init__``: its arrays come
back writeable and its admission laws never run, so a pickle written
before a carve loads silently into the class as it is after the carve
(the reflective cleanup's qa review measured a
``ReflectiveBoundary('x', 0.7)`` pickled before the albedo was removed
loading as a mirror that ignores its 0.7, and a pickled
``0.7*R + 0.3*W`` loading as an admitted ``LawSum``;
``scratch/boundary_ontology/reflective_qa_review.md``, G1). So
``ContentIdentity.__reduce__`` pickles a dataclass value as its class and
its ``init`` fields and rebuilds it by calling the constructor: every law
re-runs on load, the arrays are read-only copies again, and a pickle
written under an older schema (a removed field) fails to load with a
``TypeError`` naming the field instead of loading as a value it is not.
``FrozenMapping`` pickles as its items. The key and the pickle therefore guard the schema
twice, on the two routes a stored value can take.

Three consequences follow, each a rule for whoever changes a class.

* **A change in what a part means, with its name unchanged, raises
  the class's content version.** Set ``__content_version__`` one higher:
  the names and the order are in the tag already, but a new unit or a
  new convention for an existing part is not, and only the version says
  it.
* **Renaming a content class invalidates every cached entry that
  holds it; moving it within ``orpheus`` does not.** The key carries
  an ``orpheus`` class's qualified name and not its module, so a pure
  move between modules keeps the digests while a rename changes them.
  A rename is a cache miss and a recomputation, never a wrong answer.
  A new class whose qualified name an existing nameable class already
  holds is refused by the uniqueness gate above; rename one of the two.
* **The tag separates classes with no parts.** ``MirrorDeck`` and
  ``TranslationDeck`` have no fields, so their parts are the same empty
  sequence and only the class name distinguishes them: `[M]` 2026-10-24
  ``encode(MirrorDeck()) != encode(TranslationDeck())`` and
  ``MirrorDeck() != TranslationDeck()``, in the block above. The tag is
  load-bearing for these types, not only for schema evolution. (The
  pre-carve instance was ``VacuumInflow`` and ``ZeroFluxBoundary``: the
  test-architect's battery arm that dropped the tag reddened the row of
  the law algebra whose operand changed from one to the other, spec
  §1.5, correction 10.)

.. _content-identity-mixin:

Equality and hash are the digest
--------------------------------

:class:`~orpheus.values.content.ContentIdentity` is the mixin that
turns the digest into ``==`` and ``hash``. A class takes it in one of
two ways: as a frozen dataclass declared ``eq=False`` (so the generated
``__eq__`` and ``__hash__`` cannot shadow the mixin's), whose parts are
by default its fields with ``compare=True``; or by overriding
``content_parts()`` to return the named parts itself, which only
``FrozenMapping`` does. The mixin declares ``__slots__ = ()``, so it adds
no instance storage to a slotted class.

* ``a == b`` holds when ``a is b``, or when ``type(a) is type(b)`` and
  their digests agree. A subclass value is never equal to a value of
  its base class: an ``EnergyAxis`` and a generic ``Axis`` with the
  same fields are two values.
* ``hash(a)`` is the first 8 bytes of the digest read as a signed
  integer, so it is the same in every process.
* The digest is computed once per object and cached in a module-level
  table keyed by the object's ``id``, with an entry that is removed
  when the object dies. It is not stored on the instance: a digest in
  the instance's ``__dict__`` would be pickled with it and read back
  under a later schema, which is the stale key the schema tag exists to
  prevent. The cache is sound only because the values are frozen and
  their arrays are read-only copies.

`[M]` 2026-10-24, walking ``ContentIdentity.__subclasses__()`` at runtime
after importing every module of the ``orpheus`` package (0 import
failures; the import resolved to the worktree's tree): 64 subclasses,
63 of them concrete (``inspect.isabstract`` false; the abstract one is
``BoundaryCondition``), by package, of the 63 concrete: 3 in
``data``, 4 in ``derivations``, 1 in ``diffusion``, 9 in ``geometry``, 4
in ``mesh``, 19 in ``numerics``, 13 in ``reference``, 3 in
``specification``, 6 in ``transport`` and 1 in ``values``. (At the first
pass, 2026-10-02, the count was 22 concrete classes and the abstract
``BoundaryTraceLaw``, the predecessor of ``BoundaryCondition``; the retired law family left the walk at the wave-2
carve and the decks, the colouring values and the transport conditions
joined it.) The table lists the classes whose parts this page states:

.. list-table:: The content classes, and their parts
   :header-rows: 1
   :widths: 30 70

   * - Class
     - Parts
   * - ``Mixture``
     - every cross-section field, ``chi`` and the energy grid ``eg``
       (``None`` when the mixture has no grid); each sparse Legendre
       block as a matrix
   * - ``Materials``
     - one part, ``mixtures``: a ``FrozenMapping`` from material id to
       ``Mixture``. The ids are coerced to ``int`` at admission (an
       ``np.int64`` id is the same id); the declared order is kept for
       iteration and is not content
   * - ``Domain``
     - ``quotient``, ``regions``, ``materials``, ``roles``
   * - ``MirrorDeck``, ``TranslationDeck``
     - no parts: the class name is the content
   * - ``ColouringSymmetry``, ``FaceIsometry``, ``UncomputedSymmetries``
     - ``elements`` (the identity first); ``motion`` and ``faces``;
       ``carrier``
   * - ``WallCondition``, ``WallDisplacement``, ``BoundaryConditions``,
       ``Binding``, ``ResponseNetwork``, ``InflowTerms``
     - ``network`` and ``inflow``; ``conditions``; ``decks``, ``tags``,
       ``declared`` and ``symmetry``; ``weights``; ``uniform`` and
       ``sampled``. A sampled inflow term that is a plain object has
       identity equality and no content, so a wall holding one, and a
       binding holding that wall, has no digest
   * - ``Mesh1D``
     - ``coord``, ``edges``, ``volumes``, ``region_ids``,
       ``region_materials``, ``face_roles``; the derived ``widths``,
       ``centers`` and ``areas`` are ``compare=False``, and so is
       ``mat_ids``, a derived ``init=False`` field read out from the labels
       and the map through ``per_cell``
   * - ``Mesh2D``
     - ``edges_x``, ``edges_y``, ``mat_map``, ``face_roles``, ``coord``,
       stored as read-only copies with ``-0.0`` canonicalised
   * - ``FaceRoles``
     - a ``FrozenMapping`` subclass: one part, ``items``, the mapping
       from face to role, so the order of the faces is not content
   * - ``CellEdges``
     - ``edges``
   * - ``Axis``, ``EnergyAxis``
     - ``label``, ``shape``, ``restriction``, ``form``, ``kind``, ``support``, ``nodes``, ``layout`` (the last five read from the one stored
       index set with its form, ruling 71), and the fibration where a rule declares one; ``EnergyAxis`` adds ``edges``. The
       axis stores nothing that minted it, so no provenance is left to exclude (:ref:`spaces-generator-identity-exclusion`). Until S7 of
       the numerics untangling two family subclasses, ``HarmonicAxis`` and
       ``LegendreAxis`` (with ``spent_axis``), stood here; the layout part
       replaced them
   * - ``Modal``, the coefficient layouts
     - ``Modal``: its ``unit``. ``HarmonicLayout`` and ``LegendreLayout``:
       ``L``; ``CellLayout``: the per-axis ``edges``; ``ModeLayout``: the
       declared ``unit`` and the ``label``
   * - ``FrozenMapping``
     - one part, ``items``: its (key, value) pairs, order-free. It keeps
       the declared order for iteration, is frozen and picklable, and is
       equal only to a mapping of its own type, never to a plain
       ``dict``. It is the one spelling of a frozen mapping in the
       content types

**A retired string arm.** This section recorded the trace-law architecture
that wave 2 retired (2026-10-24); the present architecture is
:ref:`bc-architecture-of-record`, and each retired name maps to its
successor in :ref:`bc-wave2-crosswalk`. Two of those laws, ``VacuumInflow``
and ``ReflectiveBoundary``, kept a string arm in ``__eq__`` by the user's
ruling of 2026-10-01 (``VacuumInflow() == "vacuum"`` was ``True``), at a
cost stated then so nobody relied on the opposite: `[M]`
``hash(VacuumInflow()) != hash("vacuum")``, so the rule "equal values hash
alike" did not hold across the string arm. The string arm retired with
the laws.

**A deck is not a tag.** ``MirrorDeck()`` and the tag ``1`` are different
declarations and unequal (`[M]`, the block above), so two geometries that
mean the same face but spell it differently have different digests. The
failure this produces is a cache miss, never a wrong hit.

**Where the in-process keys read it.**
``MaterialMesh._contractibility_key`` folds each mixture's
``content_digest``, the material map and each axis's key: the axis's
edges, its coordinate system, its labels and its face roles (a deck's
content or an ``int`` tag), so the roles reach the in-process identity
through the axes. The boundary-law branch of that key retired with the
laws. These keys are hashed by Python and live inside one process; the
persistent key is the digest.

.. _content-identity-refusals:

The two refusals: no content, and NaN
-------------------------------------

**A value with no content is refused, never guessed.** The encoder
raises :class:`~orpheus.values.content.ContentlessError` (a
``TypeError``) on a part it cannot encode, and the message names the
path from the root value, for example
``_WithGeneratorInKey.generator: Quadrature is a mutable dataclass,
whose content can change after it is keyed`` (`[M]` 2026-10-02, a
throwaway ``Axis`` subclass admitting its provenance into the content,
:ref:`spaces-generator-identity-exclusion`). A content-identity value
holding such a part has no digest. It is then equal only to itself
(identity is the honest equality of a value with no content) and it is
unhashable, because an identity hash would let it into a persistent
key. The case in the tree is a ``WallCondition`` whose inflow holds a
sampled term that is a plain object (the ``FaceFrameInflow`` or
``LabFrameInflow`` wrapper keys by its sampler, which has identity
equality), such as the manufactured inflow of
``tests/gates/sn/verification/analytical/test_mms_declared_inflow.py``:
two walls over one such sampler object are two values, and a ``Binding``
holding one inherits the refusal
(``tests/gates/transport/test_binding.py``). A geometry cannot hold
one: it carries a deck or an ``int`` tag, never a response, so a
geometry always has a digest whatever exterior its tags are bound to.

⚠ The directional ``Quadrature`` is such a part today: it is a mutable
dataclass (``frozen=False``) with a hand-written ``_identity_key``, so
it compares and hashes by content in process but has no content
encoding (`[M]` ``encode(Quadrature.gauss_legendre(4))`` raises
``ContentlessError``). Nothing at this step keys on a quadrature; a
persistent key that must cover an S\ :sub:`N` angular discretisation
needs the quadrature moved onto the encoder first.

**NaN is refused at construction, by parsing at the boundary.** A value
holding NaN would have no equality to encode, so the refusal is placed
where the value is made, and ``==`` and ``hash`` never meet a NaN on a
value that could be constructed. The parsers, each a ``ValueError``
naming the field or parameter:

* :func:`~orpheus.values.scalars.parse_real`, the one definition of
  "a real number" in :mod:`orpheus.values` for every layer that admits numbers
  (:ref:`content-identity-one-real-parser`): it refuses ``bool`` and
  every non-real type (``TypeError``), NaN (``ValueError``, its message
  fragment ``is NaN, which is not a number``) and an integer a double
  cannot carry, passes infinities (a caller needing a finite value asks
  :func:`~orpheus.values.scalars.parse_finite_real`), and returns
  ``+0.0`` for ``-0.0``;
* a wall condition's numbers, through
  :func:`~orpheus.values.scalars.parse_finite_real` where the wall is
  made: the weight of ``WallCondition.specular`` and
  ``WallCondition.white``, the value of ``WallCondition.uniform``, the
  two amplitudes of ``WallCondition.from_amplitudes``, the weights of a
  ``ResponseNetwork`` and the uniform part and the sampled weights of an
  ``InflowTerms``. `[M]` 2026-10-24: ``WallCondition.specular(float("nan"))``
  raises ``ValueError: albedo is NaN, which is not a number`` and
  ``WallCondition.white(float("inf"))`` ``albedo is infinite, not a
  finite real number``;
* ``Mesh2D``'s edges through ``parse_positions`` (an infinite or a
  ``bool`` edge is refused) and its material map through
  ``parse_integer``: a material id is an ``int``, so a float map, even
  ``[[1.0]]``, is refused, as in ``Mesh1D``;
* every array of a ``Mixture``: the dense fields, the stored values of
  every sparse Legendre block and the energy grid through
  :func:`~orpheus.values.scalars.canonical_reals`, the message naming
  the field and the entry (since ``1fde7b59``; a loop of its own before),
  and ``chi`` through the emission-spectrum law.

The encoder refuses NaN too, as the backstop for a bare value handed to
``encode``, and it does so through the same function, so the message is
the parsers' message. Signed zero is canonicalised at both places for the
same reason: the parsers store ``+0.0`` where ``-0.0`` was given, and the
encoder maps ``-0.0`` to ``+0.0`` whatever it receives; both spell the
fold once, in :func:`~orpheus.values.scalars.canonical_real`.

.. _content-identity-one-real-parser:

One definition of a real number, at the bottom of the package graph
-------------------------------------------------------------------

Every value a key covers admits numbers: a wall condition's return
fraction, a geometry's breakpoints, a mesh's edges, a mixture's cross sections, a
table's entries, a question's offsets, and the encoder itself. Each
admission must agree with the encoder on what a number *is*, or a value
that constructs could carry bits the digest does not describe. That
agreement is one module, :mod:`orpheus.values.scalars`, which imports
nothing from ``orpheus`` and sits below the encoder that uses it (#559).
It moved twice, each time to the lowest layer whose vocabulary suffices.
First from ``orpheus/geometry/scalars.py`` to ``orpheus.numerics`` (#559,
2026-10-02), because the encoder, then in ``numerics``, needed it and may
not import the input layer. Then, with the encoder, to
:mod:`orpheus.values` (layer DAG ruling 6, 2026-10-22): a value type is a
set with an equality, the parser is the set and the encoder the equality,
and every package admits values, so both sit below every package and
import nothing from ``orpheus`` (:ref:`architecture-layering`).

**The rule** is written once, in
:func:`~orpheus.values.scalars.canonical_real`: NaN is refused (it is
not a number, and not equal to itself, so a value holding one has no
content equality), and ``-0.0`` becomes ``+0.0`` (they compare equal, so
they are one value). **The conversion** every admitting site makes is
:func:`~orpheus.values.scalars.exact_double`: the double that carries
a real scalar exactly as ``==`` sees it, which is the rule plus two
refusals,

- **an integer beyond** :math:`2^{53}` is refused. A double carries every
  integer up to :math:`2^{53}` exactly and no further: `[M]`
  ``float(2**53 + 1) == float(2**53)`` is ``True``, so admitting the
  integer would make two unequal integers one value, and ``==`` would
  separate the integer from the double stored for it. Before
  ``8122abc6`` the parsers and the encoder disagreed here (qa, `[M]`):
  ``parse_real(2**53 + 1)`` stored :math:`2^{53}` silently while the
  encoder refused the same integer;
- **a magnitude beyond the range of a double** is refused with its key.
  ``float()`` raises an unkeyed ``OverflowError`` on such a value; it is
  caught and re-raised as a ``ValueError`` naming the field. `[M]`
  ``parse_real(Fraction(10**400, 3), "x")`` reads ``x: Fraction(...) lies
  beyond the range of a double``. An integer that large is caught one
  check earlier, by the :math:`2^{53}` refusal.

Infinities are real and pass both functions; a caller that needs a
finite value asks for it (below). The functions, each adding one thing to
the one beneath it:

.. list-table:: The parsers of :mod:`orpheus.values.scalars`
   :header-rows: 1
   :widths: 26 74

   * - Function
     - What it adds
   * - ``canonical_real(value, where)``
     - the rule: NaN refused with the fragment ``which is not a number``,
       ``-0.0`` made ``+0.0``
   * - ``exact_double(value, where)``
     - the :math:`2^{53}` and overflow refusals, then ``canonical_real``;
       admits ``bool``
   * - ``canonical_reals(values, where)``
     - ``exact_double`` entrywise on an array (the integer extremes
       checked on the integers themselves, a refused entry named by its
       index): the encoder's array and sparse paths and ``Mixture``'s
       fields
   * - ``parse_real(value, where)``
     - refuses ``bool`` and every non-``Real`` type (``TypeError``), then
       ``exact_double``
   * - ``parse_finite_real(value, where)``
     - ``parse_real``, then refuses an infinity: the one spelling of
       "finite", used by the question's offsets and :math:`\tau`, the
       geometry's breakpoints and ``parse_positions``
   * - ``parse_finite_reals(value, where)``
     - ``parse_finite_real`` for every entry of an array of any rank, so a
       ``bool`` hidden in a list is refused as the scalar is; a read-only
       ``float`` copy; ``RegionwiseConstant``'s table
   * - ``parse_positive_real``, ``parse_integer``,
       ``parse_positive_integer``, ``parse_entries``, ``parse_positions``
     - the geometry's and the mesh's other inputs, each over the parsers
       above

`[M]` 2026-10-24, 25 production modules import the module (``git grep -l
'orpheus.values.scalars import' -- orpheus``, its known member
``values/content.py`` found): 5 in ``reference``, 4 each in ``geometry``
and ``numerics``, 3 in ``transport``, 2 each in ``data``, ``mesh`` and
``specification``, 1 each in ``derivations``, ``sn`` and ``values``. (At
#559, on 2026-10-02, the same grep found 13; on 2026-10-22, 27, 10 of
them in the retired ``geometry/boundary`` package and its neighbours.)

**Why the encoder admits** ``bool`` **and the parsers refuse it.** The
two answer different questions. The encoder digests a value that already
exists, and its rule is that the digest follows ``==`` (the user's ruling
of 2026-10-02, :ref:`content-identity-forms`):
``True == 1 == 1.0`` in Python, so the three encode alike, and
``Eigen(True) == Eigen(1)``. A parser decides what an *input* means at
the boundary where a value is made, and a ``bool`` given where a number
is expected (an albedo of ``True``, an offset of ``True``) is a mistake in
the call, not a number the caller meant; admitting it would turn the
mistake into a value. So ``exact_double`` admits ``bool`` and
``parse_real`` checks the type first.

**What it replaced.** Before #559 the rule had three spellings: the
encoder's private ``_real``, the geometry layer's ``parse_real``, and
``RegionwiseConstant``'s inline NaN, infinity and dtype check. The first
commit (``6b179059``) moved the module and routed the first and third
through it, and its claim that the rule was then written once was
premature: the encoder's array and sparse paths kept their own NaN
refusal and ``-0.0`` fold (qa's finding), which ``8122abc6`` routed through
``canonical_reals``. The elegance review found two more pairs in the
module itself, fixed in the same commit: "a real entry" was decided by
the coerced dtype in ``parse_finite_reals`` and by ``isinstance`` in
``parse_real`` (`[M]` ``parse_finite_reals([1.0, True])`` returned
``[1., 1.]`` while ``parse_positions`` refused the same list), and
"finite" was spelled four times. The archivist's pass found a fourth
NaN refusal, ``Mixture``'s own loop ("holds NaN, which is not a cross
section"), outside the witness's vocabulary; ``1fde7b59`` passed every
field of a mixture through ``canonical_reals`` and retired the loop.

**The witness**, ``tests/gates/values/test_one_real_parser.py`` with its
consumer half ``tests/gates/test_one_real_parser_census.py`` (the
``RegionwiseConstant`` and ``Mixture`` sites and the signed-zero
agreement, moved to the root on 2026-10-26 as a census of the values
contract over its consumers), keeps the copies from coming back (X4: the mechanism that keeps several
admitting sites equal needs a test that fails when one diverges). `[M]`
this pass, 20 rows, 20 passed under ``-O``:

- by AST over every production file, the NaN fragment ``which is not a
  number`` is written at exactly 1 site, with the activation leg that the
  site found is ``scalars.py``; first red, on the tree before #559, 2
  sites wrote it and the encoder refused NaN with a message of its own;
- a second filter in another vocabulary: by AST, every ``raise`` under
  ``orpheus/`` whose message text says ``NaN`` sits in ``scalars.py``
  (k = 1 of 1), its first red the old ``Mixture`` raise;
- every admitting site (``canonical_real``, ``parse_real``,
  ``parse_finite_real``, ``parse_finite_reals``, ``encode``,
  ``RegionwiseConstant``, ``Mixture``) refuses NaN with the one message;
- the sites agree on ``-0.0``; a finite parse refuses an infinity; a
  ``bool`` entry is refused by every parse, the list spelling included;
- the parsers and the encoder agree on what a double carries
  (:math:`2^{53} + 1` refused by ``parse_real``, by ``encode`` and by an
  encoded array; ``10**400`` and an overflowing ``Fraction`` refused with
  their key); a rank-0 array parses.

.. warning::

   **Open: the frozen encoder admits a read-only view of a writeable
   array (#561).** The encoder refuses a writeable array as a part,
   because it could change after its owner was keyed, but it checks only
   the array's own ``writeable`` flag, and a read-only VIEW over a
   writeable base passes. `[M]` this pass: a frozen content value holding
   ``base.view()`` with the view's flag cleared is admitted; after
   ``base[0] = 1.0`` the value keeps its cached digest, and a fresh value
   over the same view no longer equals it. A content type that copies its
   arrays at construction (``Mixture``, ``Mesh2D``,
   ``RegionwiseConstant``) is safe by that copy; the hole is for a type
   that stores an array uncopied. The mapping analogue was closed in
   ``8122abc6``: a ``MappingProxyType`` part is refused, since it is a
   view over a ``dict`` its caller may still hold, and
   :class:`~orpheus.values.content.FrozenMapping` encodes its own items
   through a private view over storage only it holds, byte for byte as
   before (the RECORD pins did not move). The strict array check (a view
   refused unless it owns its data) reddens at least 19 owners, measured
   by the orchestrator, which is why it is an issue and not an edit.

.. _content-identity-replaced:

What goes through the encoder, and what it replaced
---------------------------------------------------

Every space-name digest goes through the encoder: ``TensorSpace.of_axes``, the
angular and scalar trace spaces, the two radial characteristic spaces
and ``DirectSumSpace.of_pairs`` each pass a tuple of their parts to
:func:`~orpheus.values.content.name_digest`, the one 8-byte space-name
digest (the first 8 bytes of ``content_digest``, in hexadecimal), and the
three trace spaces read their face layout's content through
``CoproductLayout.structure``, the layout's ``(key, offset, size)`` triples; the
route gate S5.6 (below) reds any of them that hashes its own bytes.

**What is outside the encoder, and why.** The Sood registry's result cache
(``orpheus/derivations/continuous/sood_registry/cache.py``) keys its
entries on a SHA-256 of sorted JSON; `[M]` in the census that encoding
separates ``1`` from ``1.0`` and ``-0.0`` from ``0.0``, admits NaN,
identifies ``{1: x}`` with ``{"1": x}`` and a tuple with a list, and has
no production consumer (one test file reads it), so it is outside the
encoder. The in-process keys that compare by content within
one process and are never persisted are outside it too:
``MaterialMesh._identity_key`` and ``_contractibility_key``, the
``SNProblem`` extension of them, and ``Quadrature._identity_key``.
A rigid motion, a :class:`~orpheus.geometry.chord.ConcentricPartition`
and the characteristic reference's ``PanelBasis`` are inside it, as
:class:`~orpheus.values.content.ContentIdentity` values, because the
reference's transport block is memoised on them
(:ref:`characteristic-block-memo`); the rigid motion's own bytes key,
``RigidMotion._exact_key``, retired onto the encoder when they joined
(#405 P3 step 2c, 2026-10-15).

.. dropdown:: The encoders and keys the encoder replaced, and who read equality (`[M]` at ``1dc31163``)
   :color: muted

   The explorer's census of the existing identity machinery
   (``scratch/reference_architecture/p1step5/census.md`` §1) used the
   predicate ``git grep -nE
   "_structural_bytes|_identity_key|blake2b|hashlib|sha256|digest|_law_key|_contractibility_key|_canonicalize"``
   over ``orpheus``, ``tests``, ``derivations`` and ``tools``: 415 lines,
   308 of them one JSON ledger, with ``Axis._structural_bytes`` as the
   positive control. It found five byte encoders that produced a
   cross-process digest. All five moved onto the encoder:

   .. list-table:: The five byte encoders, `[M]` at ``1dc31163``
      :header-rows: 1
      :widths: 26 28 46

      * - Encoder
        - What it encoded
        - What it lacked
      * - ``Axis._structural_bytes`` (retired: it was read
          by ``FunctionSpace.of_axes`` for the space name until the tensor space of factors folded the factors by content)
        - the class's ``__qualname__``, then label, shape, kind and the
          weights' bytes (``EnergyAxis`` added the edges,
          ``LegendreAxis`` the spent axis)
        - it was type-tagged and length-prefixed, but encoded a scalar by
          its ``repr``, so ``1`` and ``1.0`` gave different bytes, and its
          class tag had no module and no version
      * - ``AngularTraceSpace.for_layout``
        - the ``repr`` of the face layout, then the raw bytes of
          :math:`\Omega\cdot\hat n`, the quadrature weights and the nodes
        - no type tag, no length prefix, no shape or dtype, ``-0.0`` not
          canonicalised, NaN not refused
      * - ``ScalarTraceSpace``'s name mint
        - the ``repr`` of the layout, then the raw weight bytes
        - the same; its comment said it mirrored the angular mint
      * - ``RadialCharacteristicSpace``'s name mint
        - the ``repr`` of the layout and of the levels, then the raw metric
          bytes
        - the same; the three trace mints were one encoder written three
          times
      * - ``DirectSumSpace.of_pairs``
        - the text ``"<name>:<shape>|<name>:<shape>"`` of its two blocks
        - a text join with no tags

   The three trace mints in the table (the two trace classes and the radial one) are retired with their classes: a trace summand's
   identity is the content of its factors (:ref:`bc-trace-direct-sum`), encoded by the one encoder like every tensor space.

   The in-process keys that duplicated a type's equality retired with them:
   ``Axis._identity_key`` and ``Axis``'s hand-written ``__eq__`` and
   ``__hash__`` (the dataclass fields replace them, with the generator
   declared ``compare=False``),
   ``Mixture._identity_key`` with its ``__eq__`` and ``__hash__``,
   ``CellEdges``' bytes hash, ``Mesh1D``'s hand-written ``__eq__``, and the
   ``BC`` branch of ``MaterialMesh``'s law key, which keyed a tag by
   ``("BC", kind, sorted params)`` because a tag could not be hashed.

   **Who reads equality and hash in production**, from the census's
   runtime spy (§3a: every ``__eq__`` and ``__hash__`` of the affected
   classes wrapped, 44 wrappers on 23 classes, over ``tests/gates`` with
   ``-m "not slow"``, 23 of 24 shards; ``tests/gates/derivations`` was
   excluded because it had not finished): the S\ :sub:`N` geometry intern
   (keyed on the problem and its contractibility key; 1984 hash and 1538
   equality calls, of which 44 reached a law), ``MaterialMesh``'s law key
   (44), collision probability's law refusal (109 tuple-membership
   comparisons), ``Mesh1D`` equality through ``FaceLaws`` (3) and
   ``HomogeneousProblem`` equality over its mixture (13). No production
   code used a ``Mixture``, ``Materials``, ``BC``, the geometry value (then ``StructuredGeometry``, now ``Domain``),
   ``Mesh1D`` or ``Mesh2D`` as a dictionary key. Two production keys
   changed meaning with the move: ``MaterialMesh``'s contractibility key
   folded each mixture's canonical digest, so ``-0.0`` and an explicitly
   stored zero no longer separated two mixtures there, and its law key
   keyed a ``BC`` tag by the tag itself (the law key is retired; the
   conditions key replaced it at the carve).


.. _content-identity-gates:

The gates and the fingerprint
-----------------------------

The specification of the gates is
``.claude/plans/reference_p1_spec.md`` §1.5 (re-specified 2026-10-02 by
the test-architect, with its mutation battery). Every gate is a
``foundation`` test (a software invariant of the encoder and the types,
with no theory-page label), and each carries ``rests_on``. `[M]`
2026-10-02, before the step's review fixes, ``.venv/bin/python -O -m
pytest`` over the five files: 253 collected, 253 passed; the review
fixes added rows, and their run of record is the full suite.

.. list-table:: The content-identity gates
   :header-rows: 1
   :widths: 40 10 50

   * - File
     - Rows at the first pass
     - What it holds
   * - ``tests/gates/values/test_content_identity.py``
     - 45
     - the encoder, witnessed on synthetic values of the file (the
       population of production types is the root census's, below):
       seed stability (S5.1: digests, hashes and a space name printed
       by two interpreters under ``PYTHONHASHSEED`` 1 and 2 agree, with
       a ``str`` hash as the control that the harness sees salting; its
       subprocess still builds one production value per layer from a
       source string, which the test-layer gate does not read); the
       canonical forms
       (S5.4); the route gate (S5.6: a decoy rebound over the
       encoder's one recursive entry must move the digest, the hash
       and the derived name of every synthetic subject, so a route
       still hashing its own bytes reds as a second encoder);
       the fingerprint (S5.7, of synthetic values since 2026-10-26);
       the schema tag (S5.8: a field added, renamed or reordered, a
       version raised, a class renamed each move the digest; a class
       moved is the relocation file's)
   * - ``tests/gates/values/test_content_identity_relocation.py``
     - 17
     - the type-name rule: an ``orpheus`` class relocated between two
       modules keeps every key (three encoders, four negative
       controls); a foreign same-qualname pair keys apart at every
       site
   * - ``tests/gates/test_content_identity_census.py``
     - (moved 2026-10-26)
     - the censuses of the contract over every ``orpheus`` package,
       moved from the two files above (layer DAG ruling 28):
       conformance (S5.9: every content class takes ``__hash__`` from
       the mixin and ``__eq__`` from it or a declared override, a
       dataclass is ``eq=False`` and frozen, and every concrete content
       class has a roster entry); the route gate over every roster type
       and every derived space name; the production fingerprint (a
       mixture, a hollow sphere and a material set); no two nameable
       ``orpheus`` classes share a qualified name, with two positive
       controls
   * - ``tests/gates/numerics/test_content_identity_axis.py``
     - 32
     - the ``Axis`` family: equal content is one value, a moved part
       moves the digest, pickle round trips
   * - ``tests/gates/data/test_content_identity_data.py``
     - 38
     - ``Mixture`` and ``Materials``: equal content (S5.2), each part
       perturbed (S5.3, the population read off the production
       instance), ``-0.0`` and NaN (S5.4), ``Materials`` key coercion
       and order, a pickled ``MaterialMesh``
   * - ``tests/gates/geometry/test_content_identity_geometry.py``
     - 101
     - ``Domain`` (once ``StructuredGeometry``), the decks, rigid motions, partitions
       and the colouring values: S5.2 and S5.3. (The law rows of this
       file, covering ``BC``, the registered laws, ``LawSum`` and
       ``LawScaled``, the kept string arm, the NaN and non-real
       refusals of the parameters and the contentless law of S5.5,
       retired with their subject types at the wave-2 carve; their
       successors are the transport layer's walls, gated in
       ``tests/gates/transport/``)
   * - ``tests/gates/mesh/test_content_identity_mesh.py``
     - 37
     - ``FaceRoles``, ``CellEdges``, ``Mesh1D`` and ``Mesh2D``: S5.2,
       S5.3, ``FaceRoles`` is not a ``dict``, and ``Mesh2D``'s read-only
       copies, canonical signed zero and equality (S5.10)

The population is quantified, not listed: each file declares a roster
of its types with the expected part names, a perturbation per part and
pairs of equal content. The population row of S5.3 reads the part names
off the production instance and requires the roster to perturb exactly
those, so a part added later reddens until it is perturbed; S5.9 closes
the population from the other side, so a new content class reddens
until it joins a roster. The battery of the specification ran 41
textual arms against the encoder with a positive control (every chunk
emptied: 48 new reds), and read each arm's red set against its target
row.

**The fingerprint.** S5.7 is a RECORD: it pins the hexadecimal digests
of three values built from literals, so any edit to the encoder or to
the schema of these classes reddens it on purpose. It was re-pinned once
within the step: ``FrozenMapping`` changed the schema of the geometry's
``BC`` parameters and of ``Materials``, so those two digests moved, while
mixture A's did not. It was re-pinned again on 2026-10-22, with the
question (S7.12), specification (S8.5) and observable records, when the
schema tag and the ``Enum`` encoding dropped the module of an
``orpheus`` type (layer DAG ruling 10): all 14 pins moved. `[M]` the old
schema tag and the old ``Enum`` encoding swapped back in-process together
reproduce each of the 14 old pins byte for byte, so those two are the
only cause; the tag alone reproduces 11 of the 14. It was re-pinned a
third time at the wave-2 carve (slice S1, ``6b090ff9``, 2026-10-23): the
geometry's boundary field became ``face_roles`` (the fingerprint's hollow
sphere was an albedo specular inner law and a vacuum outer law, and is
the tags 1 and 0), so one digest moved, the hollow sphere's
(``eea5d62f`` to ``42c18f89``); `[M]` ``git show 6b090ff9 --
tests/gates/values/test_content_identity.py`` changes that one pin line
and no other. The three values are
the 2-group mixture A of ``macro_xs.synthetic``, a hollow sphere of three
intervals with the tag 1 on its inner face and the tag 0 on its outer
face, and a ``Materials`` of the 2-group mixtures A and B. Every cache key of the
cache to come is a digest of this kind, so a moved digest invalidates
every stored entry; the message says so, and a re-pin carries its
reason in the commit message. The inputs are literals and IEEE-exact
arithmetic, with no output of libm or LAPACK, so the pinned bytes are
the same on every platform (V&V anti-pattern 38, never pin a platform
library's float output). Since 2026-10-26 (layer DAG ruling 28) these three
pins are ``tests/gates/test_content_identity_census.py::test_s5_7_the_production_digest_bytes_are_recorded``,
and the values file's own S5.7 pins four synthetic values of its module (an
array, a sparse matrix, a frozen part with an ``Enum``, a ``FrozenMapping``).
The ``gates`` CI workflow runs six files (the root census among them)
under ``-O`` on its Linux runner, a step named "The content digests are
the same bytes on this platform", so a platform difference in the
encoding reddens there against the pins measured on the macOS host.


