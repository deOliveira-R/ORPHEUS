"""``CHART_CONTAINS``: the membership the retiring chart answered for the 26 motions of ``motions_u2.py``.

Captured by ``capture_u2.py`` (deleted at W6 U6 with the module it read, under the ruling of 2026-10-24 that a frozen capture script goes once its fixture exists; it is in the git history). Each row is ``(motion name, four-letter membership)``; the letters are the
slab, the 1-D cylinder, the sphere and the 2-D Cartesian group.
"""
from __future__ import annotations

CHART_CONTAINS: tuple[tuple[str, str], ...] = (
    ('identity', 'TTTT'),
    ('mirror x=0', 'FTTF'),
    ('mirror y=0', 'TTTF'),
    ('mirror z=0', 'TTTT'),
    ('mirror (1,1,0)', 'FTTF'),
    ('mirror x=1', 'FFFF'),
    ('half-turn z', 'FTTF'),
    ('half-turn x', 'TTTF'),
    ('half-turn y', 'FTTF'),
    ('quarter-turn z', 'FTTF'),
    ('turn z 0.7', 'FTTF'),
    ('turn z -2.1', 'FTTF'),
    ('turn x 0.7', 'TFTF'),
    ('turn y 0.3', 'FFTF'),
    ('turn (1,1,1) 2pi/3', 'FFTF'),
    ('inversion', 'FTTF'),
    ('+e_x', 'FFFF'),
    ('+e_y', 'TFFF'),
    ('+e_z', 'TTFT'),
    ('-3.3 e_z', 'TTFT'),
    ('(1,1,1)', 'FFFF'),
    ('mirror z then +0.5 e_z', 'TTFT'),
    ('mirror x then +0.5 e_y', 'FFFF'),
    ('turn z 0.7 then +0.9 e_z', 'FTFF'),
    ('turn z 0.7 then +e_x', 'FFFF'),
    ('mirror (-sin .4, cos .4, 0)', 'FTTF'),
)
