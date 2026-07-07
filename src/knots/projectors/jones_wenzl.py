"""Jones-Wenzl projectors via Wenzl's recursion (guide section 6.4.1).

In ``TL_d`` over the loop value ``delta = -A**2 - A**-2`` define the Chebyshev
quantities ``Delta_k`` by ``Delta_{-1} = 0``, ``Delta_0 = 1``,
``Delta_{k+1} = delta Delta_k - Delta_{k-1}`` (so ``Delta_k`` is the value of the
closed ``f_k``).  Wenzl's recursion is

    f_1 = id_1 ,    f_{n+1} = f_n (x) id_1  -  (Delta_{n-1}/Delta_n) * F_n e_n F_n ,

where ``F_n = f_n (x) id_1`` is ``f_n`` embedded in ``TL_{n+1}`` and ``e_n`` is the
last TL generator.  ``f_n`` is the unique idempotent killing every cup/cap.
"""

from __future__ import annotations

from functools import lru_cache

import sympy as sp

from knots.projectors.temperley_lieb import (
    DELTA,
    Diagram,
    TLElement,
    identity_diagram,
)


@lru_cache(maxsize=None)
def chebyshev_delta(k: int) -> sp.Expr:
    """``Delta_k``: ``Delta_{-1}=0``, ``Delta_0=1``, ``Delta_{k+1}=delta Delta_k - Delta_{k-1}``."""
    if k < 0:
        return sp.Integer(0)
    if k == 0:
        return sp.Integer(1)
    prev2, prev1 = sp.Integer(1), sp.expand(DELTA)
    if k == 1:
        return prev1
    for _ in range(2, k + 1):
        prev2, prev1 = prev1, sp.expand(DELTA * prev1 - prev2)
    return prev1


def _embed(elt: TLElement, d_new: int) -> TLElement:
    """Embed a ``TL_{elt.d}`` element as ``elt (x) id`` in ``TL_{d_new}``."""
    extra = d_new - elt.d
    out: dict = {}
    for diag, coeff in elt.coeffs.items():
        arcs = set()
        for arc in diag:
            x, y = tuple(arc)
            # shift bottom-row indices (>= elt.d) up by `extra`
            nx = x + extra if x >= elt.d else x
            ny = y + extra if y >= elt.d else y
            arcs.add(frozenset((nx, ny)))
        for j in range(elt.d, elt.d + extra):  # identity on the new strands
            arcs.add(frozenset((j, j + d_new)))
        out[frozenset(arcs)] = coeff
    return TLElement(d_new, out)


@lru_cache(maxsize=None)
def jones_wenzl(n: int) -> TLElement:
    """The Jones-Wenzl projector ``f_n`` in ``TL_n``."""
    if n == 0:
        return TLElement(0, {frozenset(): sp.Integer(1)})
    if n == 1:
        return TLElement.identity(1)
    f_prev = jones_wenzl(n - 1)
    F = _embed(f_prev, n)  # f_{n-1} (x) id_1 in TL_n
    e = TLElement.generator(n, n - 2)  # e_{n-1} (last generator), 0-indexed n-2
    coeff = chebyshev_delta(n - 2) / chebyshev_delta(n - 1)
    return F - (F * e * F).scale(coeff)
