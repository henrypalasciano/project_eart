"""MOY local reductions for sl_N web evaluation (guide section 5.7).

References: Murakami-Ohtsuki-Yamada 1998; Cautis-Kamnitzer-Morrison 2014.

With ``N`` treated symbolically through ``[N] = (a - a**-1)/(q - q**-1)``, the
rules used here (sufficient for all 2-strand-braid closures, i.e. the
``(2, n)``-torus family, including the trefoil and Hopf showpieces) are:

    1. circle removal:   <1-circle> = [N],   <2-circle> = [N choose 2] = [N][N-1]/[2]
    2. (1,1)-digon:      two (1,1,2) vertices joined by two 1-edges
                         = [2] * (single 2-edge)
       (the special case where the two vertices are *also* joined by their
        2-edge is the theta graph theta(1,1,2): [2] * (2-circle) = [N][N-1].)

A closed web that cannot be reduced by these rules (which happens for some webs
of >=3-strand diagrams, where the MOY *square* move is needed) raises
``WebReductionError``; the HOMFLY driver then falls back to the skein engine.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.algebra.quantum import universal_quantum_int
from knots.webs.web import Web


class WebReductionError(RuntimeError):
    """A closed web could not be reduced by the implemented MOY rules."""


def _bracket_N() -> LaurentPoly:
    return universal_quantum_int()  # [N] = (a - 1/a)/(q - 1/q)


def _q_two() -> LaurentPoly:
    return LaurentPoly(laurent.q + 1 / laurent.q, (laurent.q,))  # [2]


def _find_digon(web: Web) -> tuple[int, int] | None:
    """Find two distinct vertices joined by *both* their 1-edges."""
    for u in web.vertices:
        p1, p2 = web.vert_one[u]
        v1 = web.port_vert[web.link1[p1]]
        v2 = web.port_vert[web.link1[p2]]
        if v1 == v2 and v1 != u:
            return (u, v1)
    return None


def _find_tadpole(web: Web) -> int | None:
    """A vertex whose two 1-ports are joined to each other (a 1-loop)."""
    for u in web.vertices:
        p1, p2 = web.vert_one[u]
        if web.link1.get(p1) == p2:
            return u
    return None


def _remove_vertex(web: Web, v: int) -> None:
    p1, p2 = web.vert_one.pop(v)
    p3 = web.vert_two.pop(v)
    for p in (p1, p2, p3):
        web.port_vert.pop(p, None)
        web.link1.pop(p, None)
        web.link2.pop(p, None)


def reduce_step(web: Web) -> LaurentPoly | None:
    """Apply one digon reduction; return its coefficient (and mutate ``web``),
    or ``None`` if no digon is present."""
    found = _find_digon(web)
    if found is None:
        return None
    u, v = found
    u2, v2 = web.vert_two[u], web.vert_two[v]
    pu, pv = web.link2[u2], web.link2[v2]  # external 2-edge partners

    _remove_vertex(web, u)
    _remove_vertex(web, v)

    if pu == v2 and pv == u2:
        # the two vertices were also joined by their 2-edge: theta(1,1,2)
        web.circles_2 += 1
    else:
        web.link2[pu] = pv
        web.link2[pv] = pu
    return _q_two()


def evaluate_web(web: Web) -> LaurentPoly:
    """Reduce a closed web to its universal-HOMFLY value in ``(q, a)``
    (``N`` symbolic via ``[N] = (a - a**-1)/(q - q**-1)``)."""
    coeff = LaurentPoly.one((laurent.q, laurent.a))
    while not web.is_vertexless():
        c = reduce_step(web)
        if c is None:
            if _find_tadpole(web) is not None:
                raise WebReductionError("web contains a 1-tadpole (needs extra MOY rules)")
            raise WebReductionError("closed web is not digon-reducible (needs the MOY square move)")
        coeff = coeff * c

    N = _bracket_N()
    Nm1 = (laurent.q * N.expr - laurent.a)  # [N-1] = q[N] - a
    binom2 = LaurentPoly(N.expr * Nm1 / (laurent.q + 1 / laurent.q), (laurent.q, laurent.a))  # [N choose 2]
    if web.circles_1:
        coeff = coeff * (N ** web.circles_1)
    if web.circles_2:
        coeff = coeff * (binom2 ** web.circles_2)
    return coeff.canonical()
