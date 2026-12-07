r"""The trial/test pair: a trial space, a test space and the factor labels tested at their nodes (concept ``pair``).

A :class:`TrialTest` is the mathematical object ``(trial, test, node_tested)``. It derives two spaces (law L11), each in one call on the whole space,
since ``dual`` and ``riesz(on=)`` exist on both arms and ``riesz(on=)`` on a sum applies where the label exists:

* ``residual_space = test.dual().riesz(on=node_tested)``, the space where :math:`A u - q` lives;
* ``functional_space = trial.dual().riesz(on=node_tested)``, the space where an output functional lives.

A label in ``node_tested`` is a label whose pairing of the test with its data runs through the label's form (both in one chart, the form leg);
on every other label the pairing runs through the canonical leg (opposite charts). L11 is a flip and not a setter: a test written in the
integrated chart on a node-tested label is the same pair in the other chart. One ``node_tested`` serves the pair and its adjoint (the adjoint
pair swaps trial and test, and the two derived spaces swap with them).

The pair holds four invariants, each a ``raise`` alive under ``-O`` (they are the type's laws, not a constructor's misuse check): trial and test are
the same sum of the same labels (the same arm at each node and the same summand labels at each sum, at any depth); at each leaf pair the factor labels
agree (the index sets under a label may differ); at each leaf and label the kinds are opposite; and ``node_tested`` names only labels of the pair.
A node-tested label on a formless slot is ``riesz``'s refusal and a whole subquotient on a singular form is ``Factor``'s; the pair adds no check in
front of either.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from orpheus.numerics.direct_sum import DirectSumSpace, SpaceArms
from orpheus.numerics.space import FunctionSpace, TensorSpace


def _walk(trial: FunctionSpace, test: FunctionSpace) -> frozenset[str]:
    r"""The factor labels of the pair, after checking that trial and test are the same tree, carry the same labels at each leaf and have opposite
    kinds at each leaf and label; a nested sum is walked through its summands, which are read by label.

    SCOPE-BOUNDARY[guard]
    machinery: a verb on spaces that returns the tree of labels and kinds (a variance skeleton), from which a pair is built with its test's kinds derived, so that a mismatched pair is unspellable
    ruling: R11 and R23 as recorded in the amendment record of .claude/plans/ontology_w1_spec.md
    revisit: when W2's typed operator ends or a second consumer needs the skeleton
    """
    match trial:
        case TensorSpace():
            if not isinstance(test, TensorSpace):
                raise ValueError("trial and test are not the same sum of the same labels")
            if set(trial.labels) != set(test.labels):
                raise ValueError("trial and test leaves carry different labels")
            for label in trial.labels:
                if trial.factor(label).kind == test.factor(label).kind:
                    raise ValueError(f"trial and test kinds must be opposite on {label!r}")
            return frozenset(trial.labels)
        case DirectSumSpace():
            if not isinstance(test, DirectSumSpace) or trial.summand_labels != test.summand_labels:
                raise ValueError("trial and test are not the same sum of the same labels")
            labels: frozenset[str] = frozenset()
            for name, summand in trial.summands:
                labels |= _walk(summand, test.summand(name))
            return labels
        case _:
            raise TypeError(f"{type(trial).__name__} is neither arm of FunctionSpace")


@dataclass(frozen=True)
class TrialTest:  # concept: pair | role: head | kind: element
    r"""The pair of a trial space and a test space with the factor labels tested at their nodes; every other label is tested by integrals.

    ``residual_space`` and ``functional_space`` are derived at construction from the three data (law L11), so a pair that cannot derive them cannot be
    built; they take part in comparison as the dataclass default does, which changes no answer since they are functions of the data.
    """

    trial: SpaceArms
    test: SpaceArms
    node_tested: frozenset[str]
    residual_space: FunctionSpace = field(init=False, repr=False)
    functional_space: FunctionSpace = field(init=False, repr=False)

    def __post_init__(self) -> None:
        labels = _walk(self.trial, self.test)
        if not self.node_tested <= labels:
            raise ValueError(f"node_tested names no label of the pair: {sorted(self.node_tested - labels)}")
        object.__setattr__(self, "residual_space", self.test.dual().riesz(on=self.node_tested))
        object.__setattr__(self, "functional_space", self.trial.dual().riesz(on=self.node_tested))
