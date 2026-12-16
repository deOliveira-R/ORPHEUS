"""The rows of W6 unit U6 (``retire-chart``; specification ``.claude/plans/ontology_w6_spec.md`` 6.7, as ruled by the
orchestrator's U6 rulings S1 to S10 of 2026-12-16): the module ``orpheus/geometry/chart.py`` is gone.

Production keeps what production reads. A question of the oriented lines is asked of ``ORIENTED_LINES.quotient(by)``
(:class:`~orpheus.geometry.manifold.LineQuotient`), the projected speed of the orbit space
(``Quotient.projected_speed``), the image of a line of ``chord.line_image``; ``half_chord`` and the two line images
moved to ``chord.py`` (the chord is their one production reader), the agreement convention to ``colouring.py``. The
closed references keep the closed forms they read in a table of their own (ruling S1):
:class:`~orpheus.derivations.common.body_forms.BodyForms`, whose ``DirectionBox`` and ``LineBox`` are the trimmed
successors of ``DirectionDomain`` and ``LineDomain`` (no stabiliser, no impact parameter, no point: no reference reads
them), and to which the two shape enumerations moved verbatim. ``Chart``, ``DirectionDomain``, ``LineDomain`` and
``SingularStratum`` are ``Retired`` rows bound by definition site (their bare words survive in prose: the theory pages
narrate the history). ``KEPT`` is empty: the five ``chart.py`` rows ``rows_w0_dead_a.py`` kept for the references left
with the module.
"""

from __future__ import annotations

from tests.gates._retired import Kept, Moved, Retired, RetiredModule, Row

ROWS: tuple[Row, ...] = (
    RetiredModule('orpheus.geometry.chart'),
    Retired('orpheus/geometry/chart.py', 'Chart'),
    Retired('orpheus/geometry/chart.py', 'DirectionDomain'),
    Retired('orpheus/geometry/chart.py', 'LineDomain'),
    Retired('orpheus/geometry/chart.py', 'SingularStratum'),
    Moved('orpheus/geometry/chart.py', 'DirectionShape', 'orpheus/derivations/common/body_forms.py', 'DirectionShape'),
    Moved('orpheus/geometry/chart.py', 'LineShape', 'orpheus/derivations/common/body_forms.py', 'LineShape'),
    Moved('orpheus/geometry/chart.py', 'half_chord', 'orpheus/geometry/chord.py', 'half_chord'),
    Moved('orpheus/geometry/chart.py', 'RadialImage', 'orpheus/geometry/chord.py', 'RadialImage'),
    Moved('orpheus/geometry/chart.py', 'AxialImage', 'orpheus/geometry/chord.py', 'AxialImage'),
    Moved('orpheus/geometry/chart.py', 'coordinates_agree', 'orpheus/geometry/colouring.py', 'coordinates_agree'),
    Moved('orpheus/geometry/chart.py', 'COORDINATE_AGREEMENT_ULPS', 'orpheus/geometry/colouring.py', 'COORDINATE_AGREEMENT_ULPS'),
)

KEPT: tuple[Kept, ...] = ()
