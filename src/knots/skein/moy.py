"""HOMFLY via the MOY web state sum (guide section 6.2) -- the central case
study, FLINT-backed.

For each crossing the skein rule is

    X_(+/-)  =  q**(+/-1) . I  -  H

where ``I`` is the identity 2-tangle (the oriented smoothing) and ``H`` is the
H-web.  Enumerating the ``2**n`` states (``I`` or ``H`` at each crossing):

    state weight  =  prod over crossings of ( q**sign  if I ;  -1  if H )
    <K>           =  sum over states of  weight * (closed-web value)

The web value is computed with ``[N]`` symbolic (universal HOMFLY) in the
rational function field ``Q(q, a)`` on FLINT polynomials.  Dividing by the
unknot value ``[N]`` and applying the framing factor ``a**(-w)`` gives the
HOMFLY bracket in ``(q, a)``; the exact reduction modulo ``q**2 - z q - 1``
(:func:`knots.algebra.fastpoly.qa_to_az`) then yields the ``(a, z)``
polynomial.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

from knots.algebra import laurent
from knots.algebra.fastpoly import CTX_QA, MLaurent, MRat, qa_to_az
from knots.algebra.laurent import LaurentPoly
from knots.diagrams import to_pd
from knots.diagrams.pd import PDCode
from knots.webs.reductions import evaluate_web_fast
from knots.webs.web import build_state_web

_QA_SYMS = (laurent.q, laurent.a)
_AZ_SYMS = (laurent.a, laurent.z)


@dataclass
class StateContribution:
    state: tuple[str, ...]
    n_H: int
    weight: LaurentPoly
    web_value: LaurentPoly


def _state_weight_fast(pd: PDCode, state: tuple[str, ...]) -> MLaurent:
    """``prod(q**sign for I) * (-1)**(#H)`` as a single monomial."""
    e = 0
    n_H = 0
    for c, choice in zip(pd.crossings, state):
        if choice == "I":
            e += c.sign
        else:
            n_H += 1
    return MLaurent.monomial(CTX_QA, (e, 0), -1 if n_H % 2 else 1)


def _web_bracket_fast(pd: PDCode) -> MRat:
    total = MRat.zero(CTX_QA)
    for state in itertools.product(("I", "H"), repeat=pd.n_crossings):
        weight = _state_weight_fast(pd, state)
        value = evaluate_web_fast(build_state_web(pd, state))
        total = total + MRat.from_laurent(weight) * value
    return total


def web_bracket(pd: PDCode) -> LaurentPoly:
    """The MOY state sum ``<K>`` in ``(q, a)`` (before unknot normalization)."""
    return LaurentPoly(_web_bracket_fast(pd).to_sympy(_QA_SYMS), _QA_SYMS).canonical()


def _homfly_via_webs_fast(pd: PDCode) -> MLaurent:
    from knots.webs.reductions import _N_UNIV

    bracket = _web_bracket_fast(pd)
    normalized = bracket / _N_UNIV
    framed = normalized * MRat.from_laurent(
        MLaurent.monomial(CTX_QA, (0, -pd.writhe()))
    )
    return qa_to_az(framed)


def homfly_via_webs(diagram) -> LaurentPoly:
    """HOMFLY ``P_K(a, z)`` via the MOY web state sum."""
    pd = to_pd(diagram)
    return LaurentPoly(_homfly_via_webs_fast(pd).to_sympy(_AZ_SYMS), _AZ_SYMS)


def web_walkthrough(diagram) -> dict:
    """Structured record of the state sum, for the trefoil notebook (6.2.3).

    Returns the per-state contributions grouped by number of ``H``-resolutions,
    the assembled bracket, the normalized bracket, and the final ``(a, z)``
    value -- all as sympy-backed ``LaurentPoly`` for presentation.
    """
    from knots.webs.reductions import _N_UNIV

    pd = to_pd(diagram)
    contributions: list[StateContribution] = []
    fast_pairs: list[tuple[MLaurent, MRat]] = []
    for state in itertools.product(("I", "H"), repeat=pd.n_crossings):
        weight = _state_weight_fast(pd, state)
        value = evaluate_web_fast(build_state_web(pd, state))
        fast_pairs.append((weight, value))
        contributions.append(
            StateContribution(
                state,
                state.count("H"),
                LaurentPoly(weight.to_sympy(_QA_SYMS), _QA_SYMS),
                LaurentPoly(value.to_sympy(_QA_SYMS), _QA_SYMS).canonical(),
            )
        )

    by_H_fast: dict[int, MRat] = {}
    bracket = MRat.zero(CTX_QA)
    for contr, (weight, value) in zip(contributions, fast_pairs):
        term = MRat.from_laurent(weight) * value
        by_H_fast[contr.n_H] = by_H_fast.get(contr.n_H, MRat.zero(CTX_QA)) + term
        bracket = bracket + term

    normalized = bracket / _N_UNIV
    framed = normalized * MRat.from_laurent(
        MLaurent.monomial(CTX_QA, (0, -pd.writhe()))
    )
    return {
        "writhe": pd.writhe(),
        "n_crossings": pd.n_crossings,
        "contributions": contributions,
        "grouped_by_H": {
            k: LaurentPoly(v.to_sympy(_QA_SYMS), _QA_SYMS).canonical()
            for k, v in sorted(by_H_fast.items())
        },
        "bracket_qa": LaurentPoly(bracket.to_sympy(_QA_SYMS), _QA_SYMS).canonical(),
        "normalized_qa": LaurentPoly(normalized.to_sympy(_QA_SYMS), _QA_SYMS).canonical(),
        "homfly_az": LaurentPoly(qa_to_az(framed).to_sympy(_AZ_SYMS), _AZ_SYMS),
    }
