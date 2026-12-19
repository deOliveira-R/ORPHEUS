"""The rows of the unit that replaces ``StructuredGeometry`` by ``Domain``: ``orpheus/geometry/structured_geometry.py`` is gone, and so are
the functions and the method that computed its measures.

``Domain`` is the one description of a one-axis (or box) body: the breakpoints are ``one_axis_factor().breakpoints``, the material ids
``materials``, the face roles ``roles`` (a mapping keyed by ``Face``), the coordinate word ``coord_of(quotient.by)``. The face areas and
the cell measures of a mesh are the density and the cell measures of ``Quotient.orbit_volume`` (an ``OrbitVolume``), so
``compute_areas_1d``, ``compute_volumes_2d`` and ``CoordSystem.measure_density`` are ``Retired`` rows bound by definition site. The
references keep the density as ``BodyForms.measure_density``, spelled from the chart's own ``measure_constant`` and
``measure_coordinate``. The rows that named the module in ``rows_w0_dead_a.py`` (``domain_extent_cm`` retired, ``is_hollow`` kept for
the references) and its kept ``CoordSystem.measure_density`` row left with the module and the method.

The teaching text of the string-coordinate refusal, kept here as the note of the ``StructuredGeometry`` row: the retired
``StructuredGeometry(coord="SLB" | "CYL" | "SPH")`` refused a string with "the string kind tags ('SLB', 'CYL', 'SPH') are retired": a coordinate
is a ``CoordSystem`` member (``CARTESIAN`` for ``"SLB"``, ``CYLINDRICAL`` for ``"CYL"``, ``SPHERICAL`` for ``"SPH"``). The refusal is now the
door's (``group_of reads a CoordSystem, got str``) and the factory names the word by its method (``Domain.slab``, ``.cylinder``, ``.sphere``).
"""

from __future__ import annotations

from tests.gates._retired import Kept, Retired, RetiredModule, Row

ROWS: tuple[Row, ...] = (
    RetiredModule('orpheus.geometry.structured_geometry'),
    Retired('orpheus/geometry/structured_geometry.py', 'StructuredGeometry'),  # the string-coordinate teaching text is in the module docstring
    Retired('orpheus/geometry/coord.py', 'compute_areas_1d'),
    Retired('orpheus/geometry/coord.py', 'compute_volumes_2d'),
    Retired('orpheus/geometry/coord.py', 'CoordSystem.measure_density'),
    Retired('orpheus/mc/solver.py', 'MCGeometry'),  # the walk samples a periodic cell: ``MCParams.geometry`` is ``Domain | MCMesh | None``
    Retired('orpheus/mc/solver.py', 'SlabPinCell'),  # ``slab_pin_cell``, a function returning a ``Domain``
    Retired('orpheus/mc/solver.py', 'ConcentricPinCell'),  # ``concentric_pin_cell``, a function returning a ``Domain``
    Retired('orpheus/mc/solver.py', '_cell_domain'),  # ``Domain.periodic_cell``
)

KEPT: tuple[Kept, ...] = ()
