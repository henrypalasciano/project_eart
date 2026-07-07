"""knots: quantum knot polynomial invariants.

A self-contained Python library that computes the Jones, HOMFLY-PT, sl(N),
colored Jones, and Kauffman F (Dubrovnik) polynomials from link diagrams,
following a unified skein-theoretic / web-calculus pipeline:

    knot/link diagram
        -> local diagrammatic rewrites at each crossing
        -> reduce closed diagrams via local rules
        -> evaluate the resulting scalar (a Laurent polynomial)
        -> framing correction -> ambient-isotopy invariant.

See ``KNOT_POLYNOMIALS_GUIDE.md`` for the full specification.
"""

from __future__ import annotations

__version__ = "0.1.0"


def __getattr__(name: str):
    """Lazily expose the high-level API (avoids importing sympy/numpy at
    ``import knots`` time unless an invariant is actually requested)."""
    _api = {
        "jones", "determinant", "homfly", "homfly_via_webs", "conway",
        "alexander", "sl_n", "colored_jones", "kauffman_f", "kauffman_lambda",
    }
    if name in _api:
        import knots.invariants as inv

        return getattr(inv, name)
    if name == "BraidWord":
        from knots.diagrams.braid import BraidWord

        return BraidWord
    if name == "PDCode":
        from knots.diagrams.pd import PDCode

        return PDCode
    raise AttributeError(f"module 'knots' has no attribute {name!r}")


__all__ = [
    "__version__",
    "BraidWord",
    "PDCode",
    "jones",
    "homfly",
    "homfly_via_webs",
    "sl_n",
    "colored_jones",
    "kauffman_f",
    "conway",
    "alexander",
    "determinant",
]
