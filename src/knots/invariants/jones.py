"""The Jones polynomial via the Kauffman bracket (guide sections 3.2, 6.1).

    V_K = (-A)**(-3 w(K)) <K>(A),   then change variable (default t = A**-4).

With this convention the right-handed trefoil (closure of ``sigma_1^3``,
writhe ``+3``) has ``V(t) = -t**4 + t**3 + t`` and the figure-eight has
``V(t) = t**2 - t + 1 - t**-1 + t**-2`` (guide section 3.4 / 10.2).
"""

from __future__ import annotations

import sympy as sp

from knots.algebra.conversions import bracket_to_jones
from knots.algebra.laurent import LaurentPoly, t
from knots.diagrams import to_pd
from knots.skein.kauffman_bracket import kauffman_bracket


def jones(diagram, *, variable: str = "t") -> LaurentPoly:
    """Jones polynomial ``V_K``.  ``variable`` in {``'t'``, ``'A'``, ``'q'``}."""
    pd = to_pd(diagram)
    bracket = kauffman_bracket(pd)
    return bracket_to_jones(bracket, pd.writhe(), variable=variable)


def determinant(diagram) -> int:
    """The knot/link determinant ``|V(-1)|`` (an easy independent check that a
    braid word represents the intended knot)."""
    v = jones(diagram, variable="t")
    # |V(-1)|: for links V has half-integer t-powers, so V(-1) is complex; take
    # its (symbolic) magnitude.  sp.Abs evaluates (-1)**(1/2) = i etc.
    return int(round(float(sp.Abs(v.expr.subs(t, -1)))))
