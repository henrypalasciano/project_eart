"""The Kauffman F (Dubrovnik) polynomial via the unoriented skein (guide 6.5).

Regular-isotopy invariant ``Lambda`` in the **Dubrovnik** normalization:

    Lambda(L+) - Lambda(L-) = z ( Lambda(L0) - Lambda(L_inf) ),

with ``L0`` the ``A`` (= X) smoothing and ``L_inf`` the ``B`` (= Y) smoothing of
:mod:`knots.diagrams.pd`.  (This is the form consistent with the loop value
``mu = (a - a**-1)/z + 1`` of the guide; the "+" Kauffman form would instead give
``mu = (a + a**-1)/z - 1``.)  ``L+`` / ``L-`` is the *unoriented* crossing type --
an isotopy-stable, per-crossing property preserved when other crossings are
smoothed -- recorded by the crossing ``sign``.  A Reidemeister-I curl multiplies
``Lambda`` by ``a**sign``.  A crossing-free diagram of ``c`` circles evaluates to
``mu**(c-1)``.  The ambient-isotopy polynomial is ``F_K = a**(-w(K)) Lambda_K``.

Termination uses an *unoriented* descending strategy: traverse each component
straight through every crossing (under ``0<->2``, over ``1<->3``), and switch the
first crossing met on its under-strand.  Switching reduces the number of such
crossings; smoothing reduces the crossing count; a descending diagram is an
unlink.  (The oriented traversal of :mod:`knots.skein.descending` cannot be used
here because the disoriented smoothing destroys a coherent orientation.)
"""

from __future__ import annotations

from knots.algebra import laurent
from knots.algebra.fastpoly import CTX_AZ, MLaurent
from knots.algebra.laurent import LaurentPoly
from knots.diagrams import to_pd
from knots.diagrams.pd import PDCode

a, z = laurent.a, laurent.z
# All values are FLINT Laurent polynomials in (a, z); sympy only at the boundary.
_MU = MLaurent.from_dict(CTX_AZ, {(1, -1): 1, (-1, -1): -1, (0, 0): 1})  # (a-1/a)/z + 1
_Z = MLaurent.monomial(CTX_AZ, (0, 1))
_ONE = MLaurent.one(CTX_AZ)

_mu_powers: list[MLaurent] = [_ONE, _MU]


def _mu_pow(k: int) -> MLaurent:
    while len(_mu_powers) <= k:
        _mu_powers.append(_mu_powers[-1] * _MU)
    return _mu_powers[k]

# straight-through partner at a crossing (unoriented): under 0<->2, over 1<->3
_THRU = {0: 2, 2: 0, 1: 3, 3: 1}


def _label_legs(pd: PDCode) -> dict[int, list[tuple[int, int]]]:
    out: dict[int, list[tuple[int, int]]] = {}
    for ci, c in enumerate(pd.crossings):
        for pos, lab in enumerate(c.legs):
            out.setdefault(lab, []).append((ci, pos))
    return out


def _trace_unoriented(pd: PDCode) -> list[list[tuple[int, int]]]:
    """Components as ordered lists of visited legs, going straight through each
    crossing.  Deterministic start: the leg carrying the smallest arc label."""
    label_legs = _label_legs(pd)

    def other_leg(leg):
        ci, pos = leg
        lab = pd.crossings[ci].legs[pos]
        for l2 in label_legs[lab]:
            if l2 != leg:
                return l2
        return leg

    all_legs = [(ci, pos) for ci in range(pd.n_crossings) for pos in range(4)]
    visited: set[tuple[int, int]] = set()
    comps: list[list[tuple[int, int]]] = []

    def leg_label(leg):
        return pd.crossings[leg[0]].legs[leg[1]]

    for start in sorted(all_legs, key=leg_label):
        if start in visited:
            continue
        comp: list[tuple[int, int]] = []
        cur = start
        while cur not in visited:
            visited.add(cur)
            comp.append(cur)
            ci, pos = cur
            exit_leg = (ci, _THRU[pos])
            visited.add(exit_leg)
            comp.append(exit_leg)
            cur = other_leg(exit_leg)
        comps.append(comp)
    return comps


# Geometric positions of the four legs (compass model of knots.diagrams.pd):
# leg0 = S, leg1 = E, leg2 = N, leg3 = W.
_POS = {0: (0, -1), 1: (1, 0), 2: (0, 1), 3: (-1, 0)}


def _geometric_writhe(pd: PDCode) -> int:
    """Writhe of the diagram computed from the *current* geometry (orient each
    component by traversal, then read each crossing's sign from leg positions).

    This is needed because, after disoriented smoothings, the stored crossing
    signs are stale; the framing of a descending sub-diagram (a possibly-curled
    unlink) must come from its actual geometry, not the stale signs.  For an
    unlink the inter-component crossings cancel regardless of the orientation
    chosen, so only the (orientation-independent) self-framing remains."""
    # in-legs (entry points) per crossing, from the unoriented traversal
    in_legs: dict[int, list[int]] = {}
    for comp in _trace_unoriented(pd):
        for k in range(0, len(comp), 2):  # comp = [in, out, in, out, ...]
            ci, pos = comp[k]
            in_legs.setdefault(ci, []).append(pos)

    total = 0
    for ci, c in enumerate(pd.crossings):
        over_in = next(p for p in in_legs[ci] if p in (1, 3))
        under_in = next(p for p in in_legs[ci] if p in (0, 2))
        over_out = _THRU[over_in]
        under_out = _THRU[under_in]
        ox = _POS[over_out][0] - _POS[over_in][0]
        oy = _POS[over_out][1] - _POS[over_in][1]
        ux = _POS[under_out][0] - _POS[under_in][0]
        uy = _POS[under_out][1] - _POS[under_in][1]
        cross = ox * uy - oy * ux
        total += 1 if cross > 0 else -1
    return total


def _first_bad_crossing(pd: PDCode) -> int | None:
    """First crossing met on its under-strand (legs 0, 2) at first visit."""
    seen: set[int] = set()
    for comp in _trace_unoriented(pd):
        for ci, pos in comp:
            if ci not in seen:
                seen.add(ci)
                if pos in (0, 2):
                    return ci
    return None


def _find_curl(pd: PDCode):
    """Find a Reidemeister-I curl: a crossing with two cyclically-adjacent legs
    carrying the same arc (a kink).  Returns ``(crossing_index, eps,
    continue_kind)`` or ``None``, where ``Lambda(D) = a**eps * Lambda(D smoothed
    out)`` and ``continue_kind`` removes the curl.

    ``eps`` is the curl's *writhe* -- an unoriented, local quantity given by the
    loop position (NOT the crossing chirality / stored sign, which is a different
    thing).  From the Kauffman-bracket R1 identity (A-smoothing = X), a loop on an
    X-pair of legs ({0,1} or {2,3}) gives ``-A**3 -> a**+1`` and is removed by Y
    ('B'); a loop on a Y-pair ({1,2} or {3,0}) gives ``-A**-3 -> a**-1`` and is
    removed by X ('A')."""
    for ci, c in enumerate(pd.crossings):
        legs = c.legs
        for p in range(4):
            qn = (p + 1) % 4
            if legs[p] == legs[qn]:
                if {p, qn} in ({0, 1}, {2, 3}):
                    return (ci, +1, "B")
                return (ci, -1, "A")
    return None


def _canonical_key(pd: PDCode):
    """Relabel-stable key (unoriented) for memoization."""
    relabel: dict[int, int] = {}
    nxt = 1
    for comp in _trace_unoriented(pd):
        for ci, pos in comp:
            lab = pd.crossings[ci].legs[pos]
            if lab not in relabel:
                relabel[lab] = nxt
                nxt += 1
    crossings = tuple(
        sorted(
            (relabel.get(c.a, 0), relabel.get(c.b, 0), relabel.get(c.c, 0), relabel.get(c.d, 0))
            for c in pd.crossings
        )
    )
    return (crossings, pd.n_free_loops)


def _lambda(pd: PDCode, memo: dict) -> MLaurent:
    if pd.n_crossings == 0:
        c = pd.n_components()
        return _mu_pow(c - 1) if c else _ONE

    # Reidemeister-I curls: remove via the framing relation (strictly reduces
    # the crossing count, and breaks the lone-kink non-termination of switching).
    curl = _find_curl(pd)
    if curl is not None:
        ci, eps, kind = curl
        reduced = _lambda(pd.resolve_crossing(ci, kind), memo)
        return MLaurent.monomial(CTX_AZ, (eps, 0)) * reduced

    bad = _first_bad_crossing(pd)
    if bad is None:  # descending -> a (possibly framed) unlink
        c = pd.n_components()
        w = _geometric_writhe(pd)  # framing of this descending diagram
        return MLaurent.monomial(CTX_AZ, (w, 0)) * _mu_pow(c - 1)

    key = _canonical_key(pd)
    hit = memo.get(key)
    if hit is not None:
        return hit

    # Dubrovnik skein: Lambda(current) = Lambda(switch) + z (Lambda(A) - Lambda(B)).
    # The L0/L_inf labelling swaps with the crossing chirality, so the net
    # coefficient of z(A - B) is the *constant* +1 (this is exactly what makes
    # Lambda Reidemeister-II invariant; a sign-dependent coefficient fails R2).
    sA = _lambda(pd.resolve_crossing(bad, "A"), memo)
    sB = _lambda(pd.resolve_crossing(bad, "B"), memo)
    sw = _lambda(pd.switch_crossing(bad), memo)
    result = sw + _Z * (sA - sB)
    memo[key] = result
    return result


def kauffman_lambda(diagram) -> LaurentPoly:
    """The regular-isotopy Kauffman polynomial ``Lambda`` (Dubrovnik/Kauffman
    form)."""
    pd = to_pd(diagram)
    return LaurentPoly(_lambda(pd, {}).to_sympy((a, z)), (a, z))


def kauffman_f(diagram) -> LaurentPoly:
    """The Kauffman F polynomial ``F_K(a, z) = a**(-w) Lambda_K``."""
    pd = to_pd(diagram)
    lam = MLaurent.monomial(CTX_AZ, (-pd.writhe(), 0)) * _lambda(pd, {})
    return LaurentPoly(lam.to_sympy((a, z)), (a, z))
