"""The canonical content encoding of ``orpheus/values/content.py``, written a second time from its module docstring, for digests recorded as
literals: a recorded digest is computed here and compared with the built object's, never copied from it.

Covered: the leaf kinds a ``Domain`` or a ``GeometrySpecification`` holds (``None``, enum members, ``bool``/``int``/``float`` as one exact double,
``Fraction``, ``str``, ``bytes``, real ndarrays, scipy sparse matrices (CSR, zeros eliminated, duplicates summed), tuples, mappings, frozensets,
content-identity objects and frozen dataclasses). A kind outside this list raises, so the encoder cannot answer silently for a part it was not
written for. The walk over a ``ContentIdentity`` reads its ``content_parts()`` (the schema: part names and their order); the bytes are this
module's own.
"""

from __future__ import annotations

import dataclasses
import enum
import hashlib
import struct
from collections.abc import Mapping
from fractions import Fraction
from typing import Any

import numpy as np

from orpheus.values.content import ContentIdentity

_TWO53 = 2**53


def _chunk(tag: bytes, payload: bytes) -> bytes:
    return tag + len(payload).to_bytes(8, "little") + payload


def _real(value: Any) -> bytes:
    x = float(value)
    if x != x:
        raise ValueError("NaN has no content")
    if isinstance(value, (int, np.integer)) and abs(int(value)) > _TWO53:
        raise ValueError("an integer beyond 2**53 has no content")
    return _chunk(b"R", struct.pack("<d", x + 0.0))  # + 0.0: -0.0 == 0.0


def _type_name(cls: type) -> str:
    module = cls.__module__
    return cls.__qualname__ if module == "orpheus" or module.startswith("orpheus.") else f"{module}:{cls.__qualname__}"


def _object(value: Any, parts: tuple[tuple[str, Any], ...]) -> bytes:
    version = getattr(type(value), "__content_version__", 1)
    schema = _chunk(b"h", (f"{_type_name(type(value))}|v{version}|" + ",".join(name for name, _ in parts)).encode())
    return _chunk(b"O", schema + b"".join(encode(part) for _, part in parts))


def encode(value: Any) -> bytes:
    if isinstance(value, ContentIdentity):
        return _object(value, value.content_parts())
    if value is None:
        return _chunk(b"N", b"")
    if isinstance(value, enum.Enum):
        return _chunk(b"E", f"{_type_name(type(value))}.{value.name}".encode())
    if isinstance(value, Fraction):
        if value.denominator == 1:
            return _real(value.numerator)
        if float(value) == value:
            return _real(float(value))
        return _chunk(b"Q", f"{value.numerator}/{value.denominator}".encode())
    if isinstance(value, (bool, int, float, np.bool_, np.integer, np.floating)):
        return _real(value)
    if isinstance(value, str):
        return _chunk(b"S", value.encode())
    if isinstance(value, bytes):
        return _chunk(b"B", value)
    if isinstance(value, np.ndarray):
        if value.dtype.kind not in "biuf":
            raise ValueError(f"dtype {value.dtype} has no content")
        shape = b"".join(int(n).to_bytes(8, "little") for n in value.shape)
        entries = np.ascontiguousarray(value.astype(np.float64) + 0.0, dtype="<f8").tobytes()
        return _chunk(b"A", _chunk(b"s", shape) + _chunk(b"d", entries))
    if hasattr(value, "tocsr") and hasattr(value, "indptr") or type(value).__module__.startswith("scipy.sparse"):
        m = value.tocsr(copy=True)
        m.data = np.asarray(m.data, dtype=np.float64)  # a stored -0.0 is a zero, and eliminate_zeros drops it below
        m.sum_duplicates()
        m.eliminate_zeros()
        m.sort_indices()
        return _chunk(b"C", b"".join(encode(np.asarray(a)) for a in (np.asarray(m.shape), np.asarray(m.indptr, dtype=np.int64), np.asarray(m.indices, dtype=np.int64), m.data)))
    if isinstance(value, tuple):
        return _chunk(b"T", b"".join(encode(v) for v in value))
    if isinstance(value, Mapping):
        return _chunk(b"M", b"".join(sorted(encode(k) + encode(v) for k, v in value.items())))
    if isinstance(value, frozenset):
        return _chunk(b"F", b"".join(sorted(encode(v) for v in value)))
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return _object(value, tuple((f.name, getattr(value, f.name)) for f in dataclasses.fields(value) if f.compare))
    raise ValueError(f"the hand encoder was not written for a {type(value).__qualname__}")


def hand_digest(value: Any) -> str:
    """The recorded digest of ``value``: BLAKE2b with a 32-byte digest of its encoding, in hex.

    Independent of the production byte rules, and not of the production schema: the walk reads ``content_parts()``, so a part that production
    drops or reorders is dropped or reordered here too. Each half has its witness. Flipping the byte order of the length field in production's
    chunk leaves a gate that compares this digest with a literal green and reddens the gate that compares production's digest with the same
    literal (the byte rules are production's to witness, here they are written twice). A ``Domain.content_parts`` that drops ``roles`` reddens
    both (the schema is the one thing the two share)."""
    return hashlib.blake2b(encode(value), digest_size=32).hexdigest()
