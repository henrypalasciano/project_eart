"""HOMFLY via the MOY web state sum (guide section 6.2) -- the central case study.

For each crossing the skein rule is

    X_(+/-)  =  q**(+/-1) . I  -  H

where ``I`` is the identity 2-tangle (the oriented smoothing) and ``H`` is the
H-web.  Enumerating the ``2**n`` states (``I`` or ``H`` at each crossing):

    state weight  =  prod over crossings of ( q**sign  if I ;  -1  if H )
    <K>           =  sum over states of  weight * (closed-web value)

The web value is computed with ``[N]`` symbolic (universal HOMFLY).  Dividing by
the unknot value ``[N]`` and applying the framing factor ``a**(-w)`` gives the
HOMFLY bracket in ``(q, a)``; ``qa_to_az`` then yields the ``(a, z)`` polynomial.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

from knots.algebra import laurent
from knots.algebra.conversions import qa_to_az
from knots.algebra.laurent import LaurentPoly
from knots.algebra.quantum import universal_quantum_int
from knots.diagrams import to_pd
from knots.diagrams.pd import PDCode
from knots.webs.reductions import evaluate_web
from knots.webs.web import build_state_web


@dataclass
class StateContribution:
    state: tuple[str, ...]
    n_H: int
    weight: LaurentPoly
    web_value: LaurentPoly


def _state_weight(pd: PDCode, state: tuple[str, ...]) -> LaurentPoly:
    w = LaurentPoly.one((laurent.q, laurent.a))
    for c, choice in zip(pd.crossings, state):
        if choice == "I":
            w = w * LaurentPoly(laurent.q**c.sign, (laurent.q,))
        else:  # H
            w = -w
    return w


def web_bracket(pd: PDCode) -> LaurentPoly:
    """The MOY state sum ``<K>`` in ``(q, a)`` (before unknot normalization)."""
    total = LaurentPoly.zero((laurent.q, laurent.a))
    for state in itertools.product(("I", "H"), repeat=pd.n_crossings):
        weight = _state_weight(pd, state)
        value = evaluate_web(build_state_web(pd, state))
        total = total + weight * value
    return total.canonical()


def homfly_via_webs(diagram) -> LaurentPoly:
    """HOMFLY ``P_K(a, z)`` via the MOY web state sum."""
    pd = to_pd(diagram)
    bracket = web_bracket(pd)
    unknot = universal_quantum_int()  # [N]
    normalized = LaurentPoly(bracket.expr / unknot.expr, (laurent.q, laurent.a))
    framed = LaurentPoly(laurent.a ** (-pd.writhe()) * normalized.expr, (laurent.q, laurent.a))
    return qa_to_az(framed)


def web_walkthrough(diagram) -> dict:
    """Structured record of the state sum, for the trefoil notebook (6.2.3).

    Returns the per-state contributions grouped by number of ``H``-resolutions,
    the assembled bracket, the normalized bracket, and the final ``(a, z)`` value.
    """
    pd = to_pd(diagram)
    contributions: list[StateContribution] = []
    for state in itertools.product(("I", "H"), repeat=pd.n_crossings):
        weight = _state_weight(pd, state)
        value = evaluate_web(build_state_web(pd, state))
        contributions.append(StateContribution(state, state.count("H"), weight, value))

    by_H: dict[int, LaurentPoly] = {}
    for contr in contributions:
        by_H.setdefault(contr.n_H, LaurentPoly.zero((laurent.q, laurent.a)))
        by_H[contr.n_H] = (by_H[contr.n_H] + contr.weight * contr.web_value).canonical()

    bracket = LaurentPoly.zero((laurent.q, laurent.a))
    for contr in contributions:
        bracket = bracket + contr.weight * contr.web_value
    bracket = bracket.canonical()

    unknot = universal_quantum_int()
    normalized = LaurentPoly(bracket.expr / unknot.expr, (laurent.q, laurent.a)).canonical()
    framed = LaurentPoly(laurent.a ** (-pd.writhe()) * normalized.expr, (laurent.q, laurent.a))
    return {
        "writhe": pd.writhe(),
        "n_crossings": pd.n_crossings,
        "contributions": contributions,
        "grouped_by_H": by_H,
        "bracket_qa": bracket,
        "normalized_qa": normalized,
        "homfly_az": qa_to_az(framed),
    }
