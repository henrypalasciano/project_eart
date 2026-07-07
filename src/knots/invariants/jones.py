"""The Jones polynomial via the Kauffman bracket (guide sections 3.2, 6.1).

    V_K = (-A)**(-3 w(K)) <K>(A),   then change variable (default t = A**-4).

With this convention the right-handed trefoil (closure of ``sigma_1^3``,
writhe ``+3``) has ``V(t) = -t**4 + t**3 + t`` and the figure-eight has
``V(t) = t**2 - t + 1 - t**-1 + t**-2`` (guide section 3.4 / 10.2).
"""

from __future__ import annotations

import sympy as sp

from knots.algebra.fastpoly import QuLaurent
from knots.algebra.laurent import A, LaurentPoly, q, t
from knots.diagrams import to_pd
from knots.diagrams.braid import BraidWord
from knots.skein.kauffman_bracket import kauffman_bracket_fast

# V = (-A)**(-3w) <K>(A), then a change of variable that only rescales
# exponents: t = A**-4, or q with t = q**2 (i.e. A = q**-1/2).
_VARIABLES = {"A": (A, 1), "t": (t, sp.Rational(-1, 4)), "q": (q, sp.Rational(-1, 2))}


def jones(diagram, *, variable: str = "t") -> LaurentPoly:
    """Jones polynomial ``V_K``.  ``variable`` in {``'t'``, ``'A'``, ``'q'``}."""
    if variable not in _VARIABLES:
        raise ValueError(f"unknown variable {variable!r}")
    if isinstance(diagram, str):
        diagram = BraidWord.parse(diagram)
    w = diagram.writhe() if isinstance(diagram, BraidWord) else to_pd(diagram).writhe()
    bracket = kauffman_bracket_fast(diagram)
    # (-A)**(-3w) = (-1)**w * A**(-3w)
    framed = bracket * QuLaurent.monomial(-3 * w, -1 if w % 2 else 1)
    sym, scale = _VARIABLES[variable]
    return LaurentPoly(framed.to_sympy(sym, exp_scale=scale), (sym,))


def determinant(diagram) -> int:
    """The knot/link determinant ``|V(-1)|`` (an easy independent check that a
    braid word represents the intended knot)."""
    v = jones(diagram, variable="t")
    # |V(-1)|: for links V has half-integer t-powers, so V(-1) is complex; take
    # its (symbolic) magnitude.  sp.Abs evaluates (-1)**(1/2) = i etc.
    return int(round(float(sp.Abs(v.expr.subs(t, -1)))))
