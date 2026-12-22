r"""The trial/test pair: a trial space, a test space and the factor labels tested at their nodes (concept ``pair``).

A :class:`~orpheus.numerics.trial_test.TrialTest` is the mathematical object ``(trial, test, node_tested)``. The residual :math:`A u - q` is the functional :math:`v \mapsto \langle v, A u - q\rangle` on the test
space, so it lives in the dual of the test; on a node-tested label that pairing runs through the label's form (both factors in one chart, the form leg), so the dual is carried back
through ``riesz`` on those labels. The output functional is the same argument on the trial. The derivation law (:eq:`spaces-trial-test-derived`) is therefore two derivations, each ONE call on the whole space, since ``dual`` and
``riesz(on=)`` exist on both arms and ``riesz(on=)`` on a sum applies where the label exists:

* ``residual_space = test.dual().riesz(on=node_tested)``;
* ``functional_space = trial.dual().riesz(on=node_tested)``.

Every label not in ``node_tested`` is tested by integrals and its pairing runs through the canonical leg (opposite charts). A test written in the integrated chart on a node-tested label
represents the same pairing in the other chart: the two pairs are two values (``==`` refuses them), related by ``riesz(on=node_tested)`` on the test and the residual together. One
``node_tested`` serves the pair and its adjoint (the adjoint pair swaps trial and test, and the two derived spaces swap with them).

``node_tested`` is a ``frozenset`` of labels. ``__post_init__`` parses it through the space algebra's one parse of a label collection (:meth:`~orpheus.numerics.space.FunctionSpace.factor_labels_in`), which normalises the collection it is given to the ``frozenset`` (a bare string is one label, never its characters) and refuses a
label the pair does not hold. The pair holds three invariants, each a ``raise`` alive under ``-O`` (they are the type's laws, not a constructor's misuse check): trial and test
are the same tree (the same arm at each node and the same summand labels in the same order at each sum, at any depth: the sameness the pairing uses, one label sequence with the legs in slot order and the summands in
summand order, and no looser notion of the pair's own; :ref:`spaces-trial-test-checks`); at each leaf pair the label sequences agree, slot order included (the index sets under a label may differ); at each leaf and label the kinds are opposite. A node-tested label on a formless slot is ``riesz``'s refusal and a whole subquotient on a singular form is ``Factor``'s;
the pair adds no check in front of either. The derivation, the meaning of a node-tested label and the worked table of cells are in :ref:`spaces-trial-test`.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from orpheus.numerics.direct_sum import DirectSumSpace, SpaceArms
from orpheus.numerics.space import FunctionSpace, TensorSpace


def _walk(trial: FunctionSpace, test: FunctionSpace) -> None:
    r"""Check that trial and test are the same tree (the same arm at each node, the same summand labels in the same order at each sum, the same label sequence at each tensor leaf) and have opposite kinds at each leaf and label; return nothing, raise on the first defect; a nested sum is walked through its summands, which are read by label.

    SCOPE-BOUNDARY[guard]
    machinery: a door that builds the pair of a trial with its test derived (``TrialTest.nodal``, over the verb ``FunctionSpace.functions``): production builds its three pairs through it, and the constructor still takes any pair, so the guard stands for a hand-built pair
    ruling: R11 and R23 as recorded in the amendment record of .claude/plans/ontology_w1_spec.md
    revisit: the guard remains for a hand-built pair and retires with the typed operator ends of W2; the default arm retires when the summand type narrows to the two arms
    """
    match trial:
        case TensorSpace():
            if not isinstance(test, TensorSpace):
                raise ValueError("trial and test are not the same sum of the same labels")
            if trial.labels != test.labels:
                raise ValueError("trial and test leaves carry different labels or a different slot order")
            for label in trial.labels:
                if trial.factor(label).kind == test.factor(label).kind:
                    raise ValueError(f"trial and test kinds must be opposite on {label!r}")
        case DirectSumSpace():
            if not isinstance(test, DirectSumSpace) or trial.summand_labels != test.summand_labels:
                raise ValueError("trial and test are not the same sum of the same labels")
            for name, summand in trial.summands:
                _walk(summand, test.summand(name))
        case _:
            raise TypeError(f"{type(trial).__name__} is neither arm of FunctionSpace")


@dataclass(frozen=True)
class TrialTest:  # concept: pair | role: head | kind: element
    r"""The pair of a trial space and a test space with the factor labels tested at their nodes; every other label is tested by integrals.

    ``node_tested`` is a ``frozenset`` of labels: ``__post_init__`` parses what it is given through :meth:`~orpheus.numerics.space.FunctionSpace.factor_labels_in` (any collection of labels is normalised to the ``frozenset``, a bare string being one label; a label the trial does not hold is refused).
    ``residual_space`` and ``functional_space`` are derived at construction from the three data (:eq:`spaces-trial-test-derived`), so a pair that cannot derive them cannot be
    built; they take part in comparison as the dataclass default does, which changes no answer since they are functions of the data.

    ``residual_space`` is the partner of the pairing of the test with the data (``DualPairing(test, node_tested).right``, :class:`~orpheus.numerics.pairing.DualPairing`) in the other word order:
    ``test.dual().riesz(on=node_tested)`` against ``test.riesz(on=node_tested).dual()``, equal by the Klein law (row 2 of the N09 gates, and rows 16 and 17 for the production pair); neither module reads the other.
    """

    trial: SpaceArms
    test: SpaceArms
    node_tested: frozenset[str]
    residual_space: SpaceArms = field(init=False, repr=False)
    functional_space: SpaceArms = field(init=False, repr=False)

    def __post_init__(self) -> None:
        _walk(self.trial, self.test)
        object.__setattr__(self, "node_tested", self.trial.factor_labels_in(self.node_tested))
        object.__setattr__(self, "residual_space", self.test.dual().riesz(on=self.node_tested))
        object.__setattr__(self, "functional_space", self.trial.dual().riesz(on=self.node_tested))

    @classmethod
    def nodal(cls, trial: SpaceArms, node_tested: frozenset[str]) -> "TrialTest":
        r"""The pair of ``trial`` with its space of nodal functions as the test (:meth:`~orpheus.numerics.space.FunctionSpace.functions`), the labels ``node_tested`` tested at their nodes: the pair a method declares on the space it allocates its flux on.

        The test of a nodal pair is derived from the trial, so the pair is legal exactly when the trial is a space of measures on every label (the kinds of ``trial`` and ``trial.functions()`` are opposite there); the general constructor takes a hand-built test.
        """
        return cls(trial, trial.functions(), node_tested)
