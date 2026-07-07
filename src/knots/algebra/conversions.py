"""Variable substitutions between the different invariant conventions
(guide sections 3.2, 3.5, 6.2.2).

    Jones from HOMFLY:  V_K(t) = P_K(a = t**-1, z = t**(1/2) - t**(-1/2))
    sl(N) from HOMFLY:  X_K(N; q) = P_K(a = q**N, z = q - q**-1)
    Jones from bracket: V_K = (-A)**(-3 w(K)) <K>(A),  with t = A**-4

The most delicate conversion is ``qa_to_az``: turning the universal HOMFLY
value (a rational function in ``q`` and ``a``, where ``a`` plays the role of
``q**N``) into a Laurent polynomial in ``a`` and ``z = q - q**-1``.  We perform
it exactly by reducing modulo the relation

    q**2 - z q - 1 = 0      (equivalently  q**-1 = q - z),

whose two roots are ``q`` and ``-q**-1``.  An expression is expressible in
``(a, z)`` iff, after reduction to degree < 2 in ``q``, its ``q**1`` coefficient
vanishes -- which is a strong, automatic correctness check on the whole HOMFLY
pipeline.
"""

from __future__ import annotations

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly, _is_zero


# ---------------------------------------------------------------------------
# (q, a) -> (a, z)
# ---------------------------------------------------------------------------
def _reduce_mod_q(poly_in_q: sp.Expr) -> tuple[sp.Expr, sp.Expr]:
    """Reduce a polynomial in ``q`` modulo ``q**2 - z q - 1`` to the form
    ``c0 + c1 q`` and return ``(c0, c1)`` (coefficients in ``q``-free symbols)."""
    rel = laurent.q**2 - laurent.z * laurent.q - 1
    rem = sp.rem(sp.expand(poly_in_q), rel, laurent.q)
    rem = sp.expand(rem)
    p = sp.Poly(rem, laurent.q)
    c0 = p.coeff_monomial(1)
    c1 = p.coeff_monomial(laurent.q)
    return sp.expand(c0), sp.expand(c1)


def qa_to_az(value: LaurentPoly | sp.Expr) -> LaurentPoly:
    """Convert an expression in ``(q, a)`` to ``(a, z)`` with ``z = q - q**-1``.

    Raises ``ValueError`` if the input is not expressible in ``(a, z)`` (i.e. its
    reduction modulo ``q**2 - z q - 1`` keeps a non-zero ``q`` term) -- this
    signals a bug upstream in the web/skein computation.
    """
    expr = value.expr if isinstance(value, LaurentPoly) else sp.sympify(value)
    expr = sp.together(expr)
    num, den = sp.fraction(expr)

    n0, n1 = _reduce_mod_q(num)
    d0, d1 = _reduce_mod_q(den)

    # Inverse of (d0 + d1 q) in Q(a, z)[q]/(q**2 - z q - 1).
    # The conjugate root of q is -q**-1 = z - q, so the field norm is
    #   (d0 + d1 q)(d0 + d1 (z - q)) = d0**2 + d0 d1 z - d1**2.
    norm = sp.expand(d0**2 + d0 * d1 * laurent.z - d1**2)
    if norm == 0:
        raise ValueError("qa_to_az: zero denominator norm")

    prod = sp.expand((n0 + n1 * laurent.q) * (d0 + d1 * (laurent.z - laurent.q)))
    p0, p1 = _reduce_mod_q(prod)

    if not _is_zero(p1):
        raise ValueError(
            "qa_to_az: expression is not expressible in (a, z) "
            f"(residual q-coefficient {sp.simplify(p1)} != 0) -- upstream bug"
        )

    result = sp.cancel(p0 / norm)
    return LaurentPoly(result, (laurent.a, laurent.z)).canonical()


# ---------------------------------------------------------------------------
# HOMFLY -> Jones / sl(N)
# ---------------------------------------------------------------------------
def homfly_to_jones(homfly: LaurentPoly) -> LaurentPoly:
    """``V_K(t) = P_K(a = t**-1, z = t**(1/2) - t**(-1/2))``."""
    out = homfly.subs(
        {
            laurent.a: 1 / laurent.t,
            laurent.z: sp.sqrt(laurent.t) - 1 / sp.sqrt(laurent.t),
        }
    )
    return LaurentPoly(out.expr, (laurent.t,)).canonical()


def homfly_to_sln(homfly: LaurentPoly, N: int, *, normalized: bool = True) -> LaurentPoly:
    """``X_K(N; q) = P_K(a = q**N, z = q - q**-1)``.

    With ``normalized=True`` the unknot evaluates to ``1`` (matching HOMFLY);
    with ``normalized=False`` it evaluates to ``[N]_q`` (the quantum dimension).
    """
    out = homfly.subs(
        {
            laurent.a: laurent.q**N,
            laurent.z: laurent.q - 1 / laurent.q,
        }
    )
    result = LaurentPoly(out.expr, (laurent.q,)).canonical()
    if not normalized:
        from knots.algebra.quantum import quantum_int

        result = (result * quantum_int(N, laurent.q)).canonical()
    return result


# ---------------------------------------------------------------------------
# Kauffman bracket -> Jones
# ---------------------------------------------------------------------------
def bracket_to_jones(
    bracket: LaurentPoly,
    writhe: int,
    *,
    variable: str = "t",
) -> LaurentPoly:
    """``V_K = (-A)**(-3 w) <K>(A)``, then change variable.

    ``variable``:
      - ``"A"``: keep the Kauffman variable ``A``;
      - ``"t"``: standard Jones variable, ``t = A**-4`` (``A = t**(-1/4)``);
      - ``"q"``: ``t = q**2`` convention, i.e. ``A = q**(-1/2)``.
    """
    f = ((-laurent.A) ** (-3 * writhe)) * bracket.expr
    f = sp.expand(f)
    if variable == "A":
        return LaurentPoly(f, (laurent.A,)).canonical()
    if variable == "t":
        out = f.subs(laurent.A, laurent.t ** sp.Rational(-1, 4))
        return LaurentPoly(out, (laurent.t,)).canonical()
    if variable == "q":
        out = f.subs(laurent.A, laurent.q ** sp.Rational(-1, 2))
        return LaurentPoly(out, (laurent.q,)).canonical()
    raise ValueError(f"unknown variable {variable!r}")


# ---------------------------------------------------------------------------
# HOMFLY (a, z) <-> (v, z)  [KnotInfo convention, v = a**-1]
# ---------------------------------------------------------------------------
def homfly_az_to_vz(homfly: LaurentPoly) -> LaurentPoly:
    """Rewrite a HOMFLY ``(a, z)`` polynomial in the KnotInfo ``(v, z)``
    convention with ``v = a**-1``."""
    out = homfly.subs({laurent.a: 1 / laurent.v})
    return LaurentPoly(out.expr, (laurent.v, laurent.z)).canonical()
