"""Symbolic Laurent polynomials (and the rational functions that appear as
intermediate values) over a fixed set of symbols.

``LaurentPoly`` is a thin, well-behaved wrapper around a ``sympy`` expression.
It supports:

- arbitrary symbol names (``q``, ``a``, ``z``, ``A``, ``t``, ...),
- **rational** exponents (e.g. ``q**(1/4)`` for the Kauffman <-> Jones
  conversion),
- arithmetic ``+``, ``-``, ``*``, ``**`` (rational powers),
- substitution of a symbol by an expression in other symbols,
- equality up to canonical form.

The single subtle point is **equality**: ``q + q**-1`` and ``(q**2 + 1)/q`` are
mathematically equal but are different ``sympy.Expr`` objects.  We canonicalize
before comparing.  Because we also declare every symbol ``positive=True``,
``sympy`` freely combines powers such as ``q**(1/2) * q**(1/2) -> q``; this is
exactly what we want for the fractional-exponent gymnastics, and it is sound
because all our variables are genuine indeterminates over a field.

Note that ``LaurentPoly`` deliberately also represents *rational functions*
(e.g. the universal quantum integer ``[N] = (a - a**-1)/(q - q**-1)``), since
those occur as intermediate values in the HOMFLY web pipeline.  Final invariant
values are honest Laurent polynomials, which can be verified with
:meth:`LaurentPoly.is_laurent_polynomial`.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import gcd
from typing import Iterable

import sympy as sp

# ---------------------------------------------------------------------------
# Canonical symbols, shared across the whole library.
#
# Every symbol is declared ``positive=True`` so that sympy combines rational
# powers (``q**(1/4) * q**(3/4) -> q``).  This is the key to making the
# Kauffman-bracket <-> Jones conversion (which needs ``q**(1/4)``) robust.
# ---------------------------------------------------------------------------
q = sp.Symbol("q", positive=True)
a = sp.Symbol("a", positive=True)
z = sp.Symbol("z", positive=True)
A = sp.Symbol("A", positive=True)
t = sp.Symbol("t", positive=True)
v = sp.Symbol("v", positive=True)  # HOMFLY (v, z) convention, v = a**-1

# Registry of the canonical (positive) symbols, keyed by name.  All parsing of
# polynomial strings MUST go through :func:`sympify_poly` so that, e.g., the
# ``t`` in a reference string is the *same* object as the ``t`` produced by the
# engines -- otherwise ``Symbol("t")`` (no assumptions) and
# ``Symbol("t", positive=True)`` print identically but never cancel.
SYMBOLS: dict[str, sp.Symbol] = {"q": q, "a": a, "z": z, "A": A, "t": t, "v": v}


def sympify_poly(s, extra: dict[str, sp.Symbol] | None = None) -> sp.Expr:
    """``sympify`` a string/expression binding standard names to the canonical
    positive symbols (so equality and power-combining behave)."""
    locals_ = dict(SYMBOLS)
    if extra:
        locals_.update(extra)
    return sp.sympify(s, locals=locals_)


def _ilcm(values: Iterable[int]) -> int:
    out = 1
    for x in values:
        x = abs(int(x))
        if x == 0:
            continue
        out = out * x // gcd(out, x)
    return out


def _canonicalize_symbols(expr: sp.Expr) -> sp.Expr:
    """Replace any free symbol by the registered positive symbol of the same
    name, so that expressions built different ways compare and combine."""
    expr = sp.sympify(expr)
    remap = {s: SYMBOLS[s.name] for s in expr.free_symbols if s.name in SYMBOLS and s is not SYMBOLS[s.name]}
    return expr.subs(remap, simultaneous=True) if remap else expr


def _integerize_powers(expr: sp.Expr) -> tuple[sp.Expr, dict[sp.Symbol, sp.Expr]]:
    """Rewrite ``expr`` so that every symbol occurs only with **integer**
    exponents, by the substitution ``s -> w**d`` where ``d`` is the lcm of the
    denominators of the rational exponents of ``s`` (so ``s**(k/d) -> w**k``).

    Returns ``(rewritten_expr, back_substitution)``.  ``rewritten_expr`` is a
    rational function in the fresh integer-power symbols, on which ``sympy``'s
    ``cancel``/``expand`` give a reliable canonical form.
    """
    expr = sp.sympify(expr)
    fwd: dict[sp.Symbol, sp.Expr] = {}
    back: dict[sp.Symbol, sp.Expr] = {}
    for s in sorted(expr.free_symbols, key=lambda x: x.sort_key()):
        dens: set[int] = set()
        for p in expr.atoms(sp.Pow):
            if p.base == s and p.exp.is_Rational:
                dens.add(int(p.exp.q))
        d = _ilcm(dens) if dens else 1
        if d == 1:
            continue
        w = sp.Dummy(positive=True)
        fwd[s] = w**d
        back[w] = s ** sp.Rational(1, d)
    return (expr.subs(fwd, simultaneous=True) if fwd else expr), back


def _canonical_expr(expr: sp.Expr) -> sp.Expr:
    """A canonical ``sympy`` form: a single cancelled fraction, expanded."""
    expr = _canonicalize_symbols(expr)
    rewritten, back = _integerize_powers(expr)
    rewritten = sp.cancel(sp.together(rewritten))
    num, den = sp.fraction(rewritten)
    num = sp.expand(num)
    den = sp.expand(den)
    rewritten = num / den if den != 1 else num
    return rewritten.subs(back, simultaneous=True) if back else rewritten


def _is_zero(expr: sp.Expr) -> bool:
    """Robust zero test for our expressions (Laurent / rational, rational
    exponents, positive symbols)."""
    expr = _canonicalize_symbols(expr)
    if expr == 0:
        return True
    rewritten, _ = _integerize_powers(expr)
    rewritten = sp.cancel(sp.together(rewritten))
    num, _ = sp.fraction(rewritten)
    return sp.expand(num) == 0


@dataclass(frozen=True)
class LaurentPoly:
    """A symbolic Laurent polynomial / rational function over ``symbols``.

    ``expr`` is the underlying sympy expression; ``symbols`` records the
    declared indeterminates (their union grows under arithmetic).
    """

    expr: sp.Expr
    symbols: tuple[sp.Symbol, ...]

    # -- constructors -------------------------------------------------------
    @classmethod
    def variable(
        cls,
        name: str,
        *,
        with_symbols: tuple[sp.Symbol, ...] | None = None,
    ) -> "LaurentPoly":
        s = sp.Symbol(name, positive=True)
        symbols = with_symbols if with_symbols is not None else (s,)
        if s not in symbols:
            symbols = tuple(symbols) + (s,)
        return cls(s, tuple(symbols))

    @classmethod
    def from_symbol(cls, s: sp.Symbol, *, symbols: tuple[sp.Symbol, ...] | None = None) -> "LaurentPoly":
        symbols = symbols if symbols is not None else (s,)
        if s not in symbols:
            symbols = tuple(symbols) + (s,)
        return cls(s, tuple(symbols))

    @classmethod
    def constant(cls, value, *, symbols: tuple[sp.Symbol, ...] = ()) -> "LaurentPoly":
        return cls(sp.sympify(value), tuple(symbols))

    @classmethod
    def zero(cls, symbols: tuple[sp.Symbol, ...] = ()) -> "LaurentPoly":
        return cls(sp.Integer(0), tuple(symbols))

    @classmethod
    def one(cls, symbols: tuple[sp.Symbol, ...] = ()) -> "LaurentPoly":
        return cls(sp.Integer(1), tuple(symbols))

    # -- helpers ------------------------------------------------------------
    def _coerce(self, other) -> "LaurentPoly":
        if isinstance(other, LaurentPoly):
            return other
        return LaurentPoly(sp.sympify(other), ())

    def _merged_symbols(self, other: "LaurentPoly") -> tuple[sp.Symbol, ...]:
        seen: list[sp.Symbol] = list(self.symbols)
        for s in other.symbols:
            if s not in seen:
                seen.append(s)
        return tuple(seen)

    # -- arithmetic ---------------------------------------------------------
    def __add__(self, other) -> "LaurentPoly":
        o = self._coerce(other)
        return LaurentPoly(self.expr + o.expr, self._merged_symbols(o))

    __radd__ = __add__

    def __sub__(self, other) -> "LaurentPoly":
        o = self._coerce(other)
        return LaurentPoly(self.expr - o.expr, self._merged_symbols(o))

    def __rsub__(self, other) -> "LaurentPoly":
        o = self._coerce(other)
        return LaurentPoly(o.expr - self.expr, self._merged_symbols(o))

    def __mul__(self, other) -> "LaurentPoly":
        o = self._coerce(other)
        return LaurentPoly(self.expr * o.expr, self._merged_symbols(o))

    __rmul__ = __mul__

    def __truediv__(self, other) -> "LaurentPoly":
        o = self._coerce(other)
        return LaurentPoly(self.expr / o.expr, self._merged_symbols(o))

    def __rtruediv__(self, other) -> "LaurentPoly":
        o = self._coerce(other)
        return LaurentPoly(o.expr / self.expr, self._merged_symbols(o))

    def __pow__(self, n) -> "LaurentPoly":
        exp = sp.Rational(n) if not isinstance(n, sp.Expr) else n
        return LaurentPoly(self.expr**exp, self.symbols)

    def __neg__(self) -> "LaurentPoly":
        return LaurentPoly(-self.expr, self.symbols)

    # -- equality / hashing -------------------------------------------------
    def __eq__(self, other) -> bool:
        if isinstance(other, LaurentPoly):
            return _is_zero(self.expr - other.expr)
        if isinstance(other, (int, sp.Expr)) or isinstance(other, sp.Rational):
            return _is_zero(self.expr - sp.sympify(other))
        return NotImplemented

    def __hash__(self) -> int:
        return hash(sp.srepr(self.canonical().expr))

    # -- canonical form -----------------------------------------------------
    def canonical(self) -> "LaurentPoly":
        return LaurentPoly(_canonical_expr(self.expr), self.symbols)

    def is_zero(self) -> bool:
        return _is_zero(self.expr)

    def is_laurent_polynomial(self) -> bool:
        """True iff this is a genuine Laurent polynomial: in lowest terms its
        denominator is a single monomial (a product of variable powers), so
        only negative powers of the variables remain -- no honest denominator."""
        rewritten, _ = _integerize_powers(self.expr)
        rewritten = sp.cancel(sp.together(rewritten))
        _, den = sp.fraction(rewritten)
        # a monomial expands to a single additive term
        return len(sp.Add.make_args(sp.expand(den))) == 1

    # -- substitution -------------------------------------------------------
    def subs(self, mapping: dict) -> "LaurentPoly":
        """Substitute symbols by expressions or ``LaurentPoly`` values."""
        sp_map: dict = {}
        extra_symbols: list[sp.Symbol] = []
        for key, val in mapping.items():
            k = key.expr if isinstance(key, LaurentPoly) else sp.sympify(key)
            if isinstance(val, LaurentPoly):
                sp_map[k] = val.expr
                extra_symbols.extend(val.symbols)
            else:
                sp_map[k] = sp.sympify(val)
                extra_symbols.extend(sp.sympify(val).free_symbols)
        new_expr = self.expr.subs(sp_map, simultaneous=True)
        # recompute the symbol set: surviving declared symbols + introduced ones
        result_free = new_expr.free_symbols
        syms: list[sp.Symbol] = [s for s in self.symbols if s in result_free]
        for s in extra_symbols:
            if s in result_free and s not in syms:
                syms.append(s)
        for s in result_free:
            if s not in syms:
                syms.append(s)
        return LaurentPoly(new_expr, tuple(syms))

    # -- presentation -------------------------------------------------------
    def as_expr(self) -> sp.Expr:
        return self.canonical().expr

    def __str__(self) -> str:
        return str(self.canonical().expr)

    def __repr__(self) -> str:
        return f"LaurentPoly({self.canonical().expr})"
