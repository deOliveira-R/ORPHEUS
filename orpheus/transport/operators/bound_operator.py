r"""``BoundOperator`` — the transport binding base: the extent check of a stored-ends operator.

The binding mechanism (two mandatory keyword-only :class:`~orpheus.numerics.space.FunctionSpace`
ends, write-once) is :class:`~orpheus.numerics.operator.StoredEndsOperator`; a bound operator is
an ARROW, and an arrow has two ends. This class adds what only the transport layer knows: the
per-END energy-conformity admission, :meth:`BoundOperator._assert_energy_extent_both_ends`. The
shared guard BODY stays single-sourced in
:mod:`~orpheus.transport.operators._energy_conformity` and each channel still wires its own
operand (data, never metadata, CS4a-R EE-3); what the base adds is the codomain leg, collapsed
onto one check when the binding is an endomorphism. A 47g→2g condensation binding, EE-8's
recorded limit, runs both legs against its own data extent.

Each channel declares its own datum fields (C: a coefficient; S: a kernel and minted faces; F: a
kernel) and its own extract-and-mint classmethods; the datum stays positional-first at every
call site and the ends are named at every exact-constructor site.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Generic

from orpheus.numerics.operator import Codomain, Domain, StoredEndsOperator
from orpheus.transport.operators._energy_conformity import (
    assert_energy_extent_conforms,
)

__all__ = ["BoundOperator"]


@dataclass(eq=False)
class BoundOperator(
    StoredEndsOperator[Domain, Codomain], Generic[Domain, Codomain],
):  # concept: ends | role: arm | kind: morphism.operator
    r"""A stored-ends operator of the transport layer, with the per-end energy-extent admission.

    ELEGANCE-DEBT[ends] #330 (W2b): this class retires when ``tests/gates/transport/test_bulk_lift.py``
    imports the numerics class and the extent check is a free function of ``_energy_conformity.py``.
    """

    def _assert_energy_extent_both_ends(
        self, data_ng: int, *, operator: str,
    ) -> None:
        r"""Per-END energy-conformity admission (CS4c §1).

        Runs the single-sourced guard against the DOMAIN's energy axis
        and — when the binding is not an endomorphism — against the
        CODOMAIN's too. The operand is the CHANNEL's own data extent
        (wired per site, data-not-metadata: CS4a-R EE-3); the collapse
        for endomorphisms keeps the common case one check.
        """
        assert_energy_extent_conforms(self.domain, data_ng, operator=operator)
        if self.codomain is not self.domain and self.codomain != self.domain:
            assert_energy_extent_conforms(
                self.codomain, data_ng, operator=operator,
            )

