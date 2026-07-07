"""Jones-Wenzl projectors via Wenzl's recursion (guide section 6.4.1),
FLINT-backed.

In ``TL_d`` over the loop value ``delta`` define the Chebyshev quantities
``Delta_k`` by ``Delta_{-1} = 0``, ``Delta_0 = 1``,
``Delta_{k+1} = delta Delta_k - Delta_{k-1}`` (so ``Delta_k`` is the Markov
closure of ``f_k``).  Wenzl's recursion is

    f_1 = id_1 ,    f_{n+1} = f_n (x) id_1  -  (Delta_{n-1}/Delta_n) * F_n e_n F_n ,

where ``F_n = f_n (x) id_1`` is ``f_n`` embedded in ``TL_{n+1}`` and ``e_n`` is
the last TL generator.  ``f_n`` is the unique idempotent killing every cup/cap.

The projector is computed once over ``Q(delta)`` (:data:`RING_DELTA`) and
cached; :func:`jones_wenzl_in_A` re-expresses it over ``Q(A)`` by evaluating
each coefficient at ``delta = -A**2 - A**-2`` (for use in cabled brackets).
"""

from __future__ import annotations

from functools import lru_cache

from flint import fmpq_poly

from knots.algebra.fastpoly import QuRat
from knots.projectors.temperley_lieb import (
    RING_A,
    RING_DELTA,
    Match,
    TLElement,
)


@lru_cache(maxsize=None)
def chebyshev_delta(k: int) -> QuRat:
    """``Delta_k`` as a polynomial in ``delta``: ``Delta_{-1} = 0``,
    ``Delta_0 = 1``, ``Delta_{k+1} = delta Delta_k - Delta_{k-1}``."""
    if k < 0:
        return QuRat.zero()
    delta = fmpq_poly([0, 1])
    prev2, prev1 = fmpq_poly([1]), delta
    if k == 0:
        return QuRat(prev2)
    for _ in range(2, k + 1):
        prev2, prev1 = prev1, delta * prev1 - prev2
    return QuRat(prev1)


def _embed(elt: TLElement, d_new: int) -> TLElement:
    """Embed a ``TL_{elt.d}`` element as ``elt (x) id`` in ``TL_{d_new}``."""
    d_old = elt.d
    extra = d_new - d_old
    out: dict = {}
    for diag, coeff in elt.coeffs.items():
        m = [-1] * (2 * d_new)
        for x in range(2 * d_old):
            y = diag[x]
            nx = x if x < d_old else x + extra
            ny = y if y < d_old else y + extra
            m[nx] = ny
        for j in range(d_old, d_new):  # identity on the new strands
            m[j], m[j + d_new] = j + d_new, j
        out[tuple(m)] = coeff
    return TLElement(d_new, out, elt.ring)


@lru_cache(maxsize=None)
def jones_wenzl(n: int) -> TLElement:
    """The Jones-Wenzl projector ``f_n`` in ``TL_n`` over ``Q(delta)``."""
    if n == 0:
        return TLElement(0, {(): QuRat.one()}, RING_DELTA)
    if n == 1:
        return TLElement.identity(1, RING_DELTA)
    f_prev = jones_wenzl(n - 1)
    F = _embed(f_prev, n)  # f_{n-1} (x) id_1 in TL_n
    e = TLElement.generator(n, n - 2, RING_DELTA)  # e_{n-1} (last), 0-indexed n-2
    coeff = chebyshev_delta(n - 2) / chebyshev_delta(n - 1)
    return F - (F * e * F).scale(coeff)


@lru_cache(maxsize=None)
def jones_wenzl_in_A(n: int) -> TLElement:
    """``f_n`` with coefficients in ``Q(A)`` (``delta = -A**2 - A**-2``)."""
    f = jones_wenzl(n)
    delta_A = RING_A.loop
    return TLElement(
        f.d,
        {diag: c.compose(delta_A) for diag, c in f.coeffs.items()},
        RING_A,
    )


__all__ = ["chebyshev_delta", "jones_wenzl", "jones_wenzl_in_A", "Match"]
