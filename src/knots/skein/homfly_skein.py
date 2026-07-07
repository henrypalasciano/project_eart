"""HOMFLY-PT polynomial via the classical skein recursion (guide section 3.3).

Skein relation (our orientation convention; ``sigma_i`` is a positive crossing):

    a P(L+) - a**-1 P(L-) = z P(L0),     P(unknot) = 1,

so a split union with an extra unknot multiplies by ``delta = (a - a**-1)/z``.
Solved for the crossing being processed:

    L+ :  P = a**-2 P(switch) + a**-1 z P(smooth)
    L- :  P = a**2  P(switch) - a    z P(smooth)

We process the first crossing met on its under-strand (descending strategy,
:mod:`knots.skein.descending`); ``switch`` makes it descending there and
``smooth`` (the oriented smoothing) removes it, so the recursion terminates at
an unlink.  This is a robust, fully general engine; it is the workhorse and the
cross-check for the MOY web state sum.
"""

from __future__ import annotations

from knots.algebra.fastpoly import CTX_AZ, MLaurent
from knots.algebra.laurent import LaurentPoly, a, z
from knots.diagrams import to_pd
from knots.diagrams.pd import PDCode
from knots.skein.descending import canonical_key, first_bad_crossing

# All values are FLINT Laurent polynomials in (a, z); sympy only at the boundary.
_DELTA = MLaurent.from_dict(CTX_AZ, {(1, -1): 1, (-1, -1): -1})  # (a - a**-1)/z
_A_M2 = MLaurent.monomial(CTX_AZ, (-2, 0))  # a**-2
_A_P2 = MLaurent.monomial(CTX_AZ, (2, 0))  # a**2
_ZA_M1 = MLaurent.monomial(CTX_AZ, (-1, 1))  # z/a
_ZA_P1 = MLaurent.monomial(CTX_AZ, (1, 1), -1)  # -a*z
_ONE = MLaurent.one(CTX_AZ)

_delta_powers: list[MLaurent] = [_ONE, _DELTA]


def _unlink_value(n_components: int) -> MLaurent:
    while len(_delta_powers) < n_components:
        _delta_powers.append(_delta_powers[-1] * _DELTA)
    return _delta_powers[n_components - 1] if n_components else _ONE


def _homfly(pd: PDCode, memo: dict) -> MLaurent:
    if pd.n_crossings == 0:
        return _unlink_value(pd.n_components())

    bad = first_bad_crossing(pd)
    if bad is None:
        # descending diagram -> unlink
        return _unlink_value(pd.n_components())

    key = canonical_key(pd)
    hit = memo.get(key)
    if hit is not None:
        return hit

    switched = pd.switch_crossing(bad)
    smoothed = pd.resolve_crossing(bad, "0")  # oriented smoothing
    p_switch = _homfly(switched, memo)
    p_smooth = _homfly(smoothed, memo)

    if pd.crossings[bad].sign == 1:  # L+
        result = _A_M2 * p_switch + _ZA_M1 * p_smooth
    else:  # L-
        result = _A_P2 * p_switch + _ZA_P1 * p_smooth
    memo[key] = result
    return result


def homfly_skein(diagram) -> LaurentPoly:
    """HOMFLY-PT polynomial ``P_K(a, z)`` via skein recursion."""
    pd = to_pd(diagram)
    return LaurentPoly(_homfly(pd, {}).to_sympy((a, z)), (a, z))
