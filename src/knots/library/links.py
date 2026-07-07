"""Standard links as braid words (guide section 7.2)."""

from __future__ import annotations

from knots.diagrams.braid import BraidWord
from knots.library.knots import torus_2_n


def hopf(positive: bool = True) -> BraidWord:
    """The Hopf link, closure of ``sigma_1^(+/-2)``."""
    return torus_2_n(2 if positive else -2)


def solomon() -> BraidWord:
    """The Solomon link = ``(2, 4)`` torus link, closure of ``sigma_1^4``."""
    return torus_2_n(4)


def borromean() -> BraidWord:
    """The Borromean rings, closure of ``(sigma_1 sigma_2**-1)^3`` in ``B_3``
    (3-component link)."""
    return BraidWord(3, tuple([1, -2] * 3))


def whitehead() -> BraidWord:
    """The Whitehead link (L5a1), a 2-component, 5-crossing link.

    Closure of ``sigma_1 sigma_1 sigma_2**-1 sigma_1 sigma_2**-1`` in ``B_3``;
    validated (2 components, determinant 8) in the test suite."""
    return BraidWord(3, (1, 1, -2, 1, -2))
