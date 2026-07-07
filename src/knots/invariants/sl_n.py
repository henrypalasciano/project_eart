"""The sl(N) polynomial, by two independent routes (guide section 6.3).

  - Route A: specialize HOMFLY, ``X_N(K; q) = P_K(a = q**N, z = q - q**-1)``
    (works for any diagram).
  - Route B: the sl(N) R-matrix on a braid closure plus the quantum trace
    (works for braid words).

Both are normalized so the unknot is ``1`` (``normalized=True``) or ``[N]_q``
(``normalized=False``); they agree on every test knot (cross-validated).
"""

from __future__ import annotations

from knots.algebra.conversions import homfly_to_sln
from knots.algebra.laurent import LaurentPoly
from knots.diagrams.braid import BraidWord
from knots.invariants.homfly import homfly
from knots.rmatrix.sl_n import sl_n_rmatrix

__all__ = ["sl_n", "sl_n_via_homfly", "sl_n_via_rmatrix"]


def sl_n_via_homfly(diagram, N: int, *, normalized: bool = True) -> LaurentPoly:
    """Route A: sl(N) by specializing HOMFLY at ``a = q**N``."""
    return homfly_to_sln(homfly(diagram), N, normalized=normalized)


def sl_n_via_rmatrix(braid: BraidWord, N: int, *, normalized: bool = True) -> LaurentPoly:
    """Route B: sl(N) via the R-matrix quantum trace of a braid closure."""
    if not isinstance(braid, BraidWord):
        raise TypeError("Route B (R-matrix) requires a BraidWord")
    return sl_n_rmatrix(braid, N, normalized=normalized)


def sl_n(diagram, N: int, *, route: str = "A", normalized: bool = True) -> LaurentPoly:
    """The sl(N) polynomial.  ``route`` in {``'A'`` (HOMFLY), ``'B'`` (R-matrix)}."""
    if route == "A":
        return sl_n_via_homfly(diagram, N, normalized=normalized)
    if route == "B":
        return sl_n_via_rmatrix(diagram, N, normalized=normalized)
    raise ValueError(f"unknown route {route!r}")
