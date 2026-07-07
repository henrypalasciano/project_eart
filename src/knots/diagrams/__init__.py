"""Layer 2: link diagrams (braid words and PD codes)."""

from __future__ import annotations

from knots.diagrams.braid import BraidWord, braid_to_pd
from knots.diagrams.pd import Crossing, PDCode

__all__ = ["BraidWord", "braid_to_pd", "Crossing", "PDCode", "to_pd"]


def to_pd(diagram) -> PDCode:
    """Coerce a ``BraidWord`` / ``PDCode`` / braid-word string to a ``PDCode``."""
    if isinstance(diagram, PDCode):
        return diagram
    if isinstance(diagram, BraidWord):
        return diagram.to_pd()
    if isinstance(diagram, str):
        return BraidWord.parse(diagram).to_pd()
    raise TypeError(f"cannot interpret {type(diagram).__name__} as a diagram")
