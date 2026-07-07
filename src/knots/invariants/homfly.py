"""The HOMFLY-PT polynomial (guide section 6.2).

Two engines are provided:

  - :func:`homfly_via_webs` -- the MOY web state sum (the central case study);
    exact for all 2-strand-braid closures (the ``(2, n)``-torus family) and the
    showpiece trefoil/Hopf computations.
  - :func:`homfly` (the public entry point) -- tries the web state sum and, when
    a web is not reducible by the implemented MOY rules, falls back to the
    fully general classical skein engine.  Both are cross-validated.

Result is a Laurent polynomial in ``(a, z)`` with ``P(unknot) = 1``.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly, t
from knots.diagrams import to_pd
from knots.skein.homfly_skein import homfly_skein
from knots.skein.moy import homfly_via_webs
from knots.webs.reductions import WebReductionError

__all__ = ["homfly", "homfly_via_webs", "homfly_skein", "alexander", "conway"]


def homfly(diagram, *, method: str = "auto") -> LaurentPoly:
    """HOMFLY-PT polynomial ``P_K(a, z)``.

    ``method``:
      - ``"auto"``  : MOY webs where possible, else the skein engine;
      - ``"webs"``  : force the MOY web state sum;
      - ``"skein"`` : force the classical skein recursion.
    """
    pd = to_pd(diagram)
    if method == "skein":
        return homfly_skein(pd)
    if method == "webs":
        return homfly_via_webs(pd)
    if method == "auto":
        try:
            return homfly_via_webs(pd)
        except WebReductionError:
            return homfly_skein(pd)
    raise ValueError(f"unknown method {method!r}")


def conway(diagram) -> LaurentPoly:
    """The Conway polynomial ``nabla(z)`` = HOMFLY at ``a = 1``."""
    P = homfly(diagram)
    out = P.subs({laurent.a: 1})
    return LaurentPoly(out.expr, (laurent.z,)).canonical()


def alexander(diagram) -> LaurentPoly:
    """The Alexander polynomial ``Delta(t)`` (Conway-normalized), via HOMFLY at
    ``a = 1``, ``z = t**(1/2) - t**(-1/2)``."""
    P = homfly(diagram)
    out = P.subs({laurent.a: 1, laurent.z: sp.sqrt(t) - 1 / sp.sqrt(t)})
    return LaurentPoly(out.expr, (t,)).canonical()
