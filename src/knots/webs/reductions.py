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

from knots.algebra import laurent
from knots.algebra.fastpoly import CTX_QA, MLaurent, MRat
from knots.algebra.laurent import LaurentPoly
from knots.webs.web import Web


class WebReductionError(RuntimeError):
    """A closed web could not be reduced by the implemented MOY rules."""


# FLINT constants over Q(q, a): the universal [N] = (a - a**-1)/(q - q**-1),
# [N-1] = q[N] - a, [N choose 2] = [N][N-1]/[2], and [2] = q + q**-1.
_Q_TWO = MLaurent.from_dict(CTX_QA, {(1, 0): 1, (-1, 0): 1})
_N_UNIV = MRat(
    MLaurent.from_dict(CTX_QA, {(0, 1): 1, (0, -1): -1}),
    MLaurent.from_dict(CTX_QA, {(1, 0): 1, (-1, 0): -1}),
)
_NM1_UNIV = MRat.from_laurent(MLaurent.monomial(CTX_QA, (1, 0))) * _N_UNIV - MRat.from_laurent(
    MLaurent.monomial(CTX_QA, (0, 1))
)
_BINOM2_UNIV = _N_UNIV * _NM1_UNIV / MRat.from_laurent(_Q_TWO)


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


def _reduce_step_fast(web: Web) -> MLaurent | None:
    """Apply one digon reduction; return its coefficient ``[2]`` (and mutate
    ``web``), or ``None`` if no digon is present."""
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
    return _Q_TWO


def evaluate_web_fast(web: Web) -> MRat:
    """Reduce a closed web to its universal-HOMFLY value in ``Q(q, a)``
    (``N`` symbolic via ``[N] = (a - a**-1)/(q - q**-1)``)."""
    coeff = MLaurent.one(CTX_QA)
    while not web.is_vertexless():
        c = _reduce_step_fast(web)
        if c is None:
            if _find_tadpole(web) is not None:
                raise WebReductionError("web contains a 1-tadpole (needs extra MOY rules)")
            raise WebReductionError("closed web is not digon-reducible (needs the MOY square move)")
        coeff = coeff * c

    out = MRat.from_laurent(coeff)
    if web.circles_1:
        out = out * _N_UNIV ** web.circles_1
    if web.circles_2:
        out = out * _BINOM2_UNIV ** web.circles_2
    return out


def reduce_step(web: Web) -> LaurentPoly | None:
    """Apply one digon reduction; return its coefficient (and mutate ``web``),
    or ``None`` if no digon is present."""
    c = _reduce_step_fast(web)
    if c is None:
        return None
    return LaurentPoly(c.to_sympy((laurent.q, laurent.a)), (laurent.q,))


def evaluate_web(web: Web) -> LaurentPoly:
    """Reduce a closed web to its universal-HOMFLY value in ``(q, a)``
    (``N`` symbolic via ``[N] = (a - a**-1)/(q - q**-1)``)."""
    value = evaluate_web_fast(web)
    return LaurentPoly(
        value.to_sympy((laurent.q, laurent.a)), (laurent.q, laurent.a)
    ).canonical()
