"""Validation of the library against external trusted databases (KnotInfo).

Requires the optional ``validation`` extra: ``uv sync --extra validation``
(installs ``database_knotinfo``).
"""

from __future__ import annotations

from knots.validation.knotinfo import (
    RowResult,
    dubrovnik_to_kauffman,
    load_knots,
    load_links,
    parse_braid_notation,
    parse_poly,
    summarize,
    validate_knots,
    validate_links,
    validate_row,
)

__all__ = [
    "RowResult",
    "dubrovnik_to_kauffman",
    "load_knots",
    "load_links",
    "parse_braid_notation",
    "parse_poly",
    "summarize",
    "validate_knots",
    "validate_links",
    "validate_row",
]
