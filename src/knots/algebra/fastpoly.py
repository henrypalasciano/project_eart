"""FLINT-backed exact polynomial arithmetic for the compute engines.

The public API of the library speaks :class:`knots.algebra.laurent.LaurentPoly`
(a sympy wrapper -- convenient, but far too slow for the inner loops of the
skein recursions, the R-matrix trace, and above all the Temperley-Lieb /
Jones-Wenzl algebra).  This module provides the *internal* arithmetic those
engines run on, built on `python-flint <https://python-flint.readthedocs.io>`_
(exact rational arithmetic in C):

- :class:`QuLaurent` -- univariate Laurent polynomial over Q, stored as an
  ``fmpq_poly`` plus an exponent offset (``x**off * poly``).  Used for the
  Kauffman bracket (variable ``A``) and the sl(N) R-matrix trace (``q``).
- :class:`QuRat` -- univariate rational function over Q, a gcd-reduced pair of
  ``fmpq_poly``.  Used as the coefficient *field* of the Temperley-Lieb
  algebra: Q(delta) for the Jones-Wenzl recursion, Q(A) for cabled brackets.
- :class:`MLaurent` -- multivariate Laurent polynomial over Q, an
  ``fmpq_mpoly`` plus an offset vector.  Used by the HOMFLY / Kauffman-F skein
  engines in ``(a, z)`` and the MOY web engine in ``(q, a)``.
- :class:`MRat` -- multivariate rational function (gcd-reduced ``MLaurent``
  pair).  Used for universal-[N] web values in Q(q, a).
- :func:`qa_to_az` -- the exact ``(q, a) -> (a, z)`` HOMFLY conversion,
  reducing modulo ``q**2 - z*q - 1`` (same mathematics as
  :func:`knots.algebra.conversions.qa_to_az`, but on FLINT polynomials).

Every engine converts to a sympy-backed ``LaurentPoly`` only at its public
boundary (:meth:`QuLaurent.to_sympy`, :meth:`MLaurent.to_sympy`), so all
existing conversions, reference-value comparisons, and the public API are
unchanged.
"""

from __future__ import annotations

from functools import lru_cache
from typing import Iterable

import sympy as sp
from flint import Ordering, fmpq, fmpq_mpoly, fmpq_mpoly_ctx, fmpq_poly

# ---------------------------------------------------------------------------
# univariate Laurent polynomials over Q
# ---------------------------------------------------------------------------


@lru_cache(maxsize=None)
def _xpow(k: int) -> fmpq_poly:
    """The monomial ``x**k`` (``k >= 0``) as an ``fmpq_poly``."""
    return fmpq_poly([0] * k + [1])


class QuLaurent:
    """A univariate Laurent polynomial over Q: ``x**off * p`` with ``p`` an
    ``fmpq_poly`` whose constant coefficient is non-zero (unless ``p == 0``)."""

    __slots__ = ("p", "off")

    def __init__(self, p: fmpq_poly, off: int = 0):
        if not p:
            off = 0
        else:
            v = 0
            while p[v] == 0:
                v += 1
            if v:
                p = p // _xpow(v)
                off += v
        self.p = p
        self.off = off

    # -- constructors --------------------------------------------------------
    @classmethod
    def zero(cls) -> "QuLaurent":
        return cls(fmpq_poly([]))

    @classmethod
    def one(cls) -> "QuLaurent":
        return cls(fmpq_poly([1]))

    @classmethod
    def monomial(cls, e: int, c=1) -> "QuLaurent":
        """``c * x**e`` (``e`` may be negative)."""
        return cls(fmpq_poly([fmpq(c)]), e)

    @classmethod
    def from_coeffs(cls, coeffs: Iterable, off: int = 0) -> "QuLaurent":
        return cls(fmpq_poly([fmpq(c) for c in coeffs]), off)

    # -- coercion ------------------------------------------------------------
    @staticmethod
    def _coerce(other) -> "QuLaurent | None":
        if isinstance(other, QuLaurent):
            return other
        if isinstance(other, (int, fmpq)):
            return QuLaurent(fmpq_poly([fmpq(other)]))
        return None

    # -- arithmetic ----------------------------------------------------------
    def __add__(self, other) -> "QuLaurent":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        if not self.p:
            return o
        if not o.p:
            return self
        off = min(self.off, o.off)
        return QuLaurent(self.p * _xpow(self.off - off) + o.p * _xpow(o.off - off), off)

    __radd__ = __add__

    def __sub__(self, other) -> "QuLaurent":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return self + (-o)

    def __rsub__(self, other) -> "QuLaurent":
        return (-self) + other

    def __mul__(self, other) -> "QuLaurent":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return QuLaurent(self.p * o.p, self.off + o.off)

    __rmul__ = __mul__

    def __neg__(self) -> "QuLaurent":
        return QuLaurent(-self.p, self.off)

    def __pow__(self, k: int) -> "QuLaurent":
        if k < 0:
            if self.p.degree() != 0:
                raise ValueError("negative power of a non-monomial QuLaurent")
            return QuLaurent(fmpq_poly([1 / self.p[0]]), self.off * k)
        return QuLaurent(self.p**k, self.off * k)

    def divexact(self, other: "QuLaurent") -> "QuLaurent":
        """Exact Laurent division; raises ``ValueError`` if not divisible."""
        q, r = divmod(self.p, other.p)
        if r:
            raise ValueError("QuLaurent.divexact: inexact division")
        return QuLaurent(q, self.off - other.off)

    # -- predicates ----------------------------------------------------------
    def is_zero(self) -> bool:
        return not self.p

    def __bool__(self) -> bool:
        return bool(self.p)

    def __eq__(self, other) -> bool:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return self.off == o.off and self.p == o.p

    def __hash__(self) -> int:
        return hash((self.off, tuple(self.p.coeffs())))

    # -- presentation --------------------------------------------------------
    def terms(self) -> list[tuple[int, fmpq]]:
        """``[(exponent, coefficient), ...]`` with absolute exponents."""
        return [
            (self.off + i, self.p[i])
            for i in range(self.p.degree() + 1)
            if self.p[i] != 0
        ]

    def to_sympy(self, sym: sp.Symbol, exp_scale=1) -> sp.Expr:
        """As a sympy expression in ``sym`` (exponents multiplied by
        ``exp_scale``, e.g. ``Rational(1, 2)`` for the ``A -> sqrt(q)`` map)."""
        scale = sp.Rational(exp_scale)
        return sp.Add(
            *[sp.Rational(str(c)) * sym ** (e * scale) for e, c in self.terms()]
        )

    def __repr__(self) -> str:
        return f"QuLaurent(x**{self.off} * ({self.p}))"


# ---------------------------------------------------------------------------
# univariate rational functions over Q
# ---------------------------------------------------------------------------

_ONE_POLY = fmpq_poly([1])


class QuRat:
    """A rational function ``n / d`` over Q in one variable, kept gcd-reduced
    with a monic denominator (a canonical form, so ``==`` is comparison)."""

    __slots__ = ("n", "d")

    def __init__(self, n: fmpq_poly, d: fmpq_poly = _ONE_POLY, *, reduce: bool = True):
        if not d:
            raise ZeroDivisionError("QuRat: zero denominator")
        if not n:
            n, d = fmpq_poly([]), _ONE_POLY
        elif reduce:
            if d.degree() > 0:
                g = n.gcd(d)
                if g.degree() > 0:
                    n, d = n // g, d // g
            lead = d[d.degree()]
            if lead != 1:
                n, d = n / lead, d / lead
        self.n = n
        self.d = d

    # -- constructors --------------------------------------------------------
    @classmethod
    def zero(cls) -> "QuRat":
        return cls(fmpq_poly([]))

    @classmethod
    def one(cls) -> "QuRat":
        return cls(_ONE_POLY)

    @classmethod
    def from_int(cls, c) -> "QuRat":
        return cls(fmpq_poly([fmpq(c)]))

    @classmethod
    def x(cls) -> "QuRat":
        return cls(fmpq_poly([0, 1]))

    # -- coercion ------------------------------------------------------------
    @staticmethod
    def _coerce(other) -> "QuRat | None":
        if isinstance(other, QuRat):
            return other
        if isinstance(other, (int, fmpq)):
            return QuRat(fmpq_poly([fmpq(other)]))
        if isinstance(other, fmpq_poly):
            return QuRat(other)
        return None

    # -- arithmetic ----------------------------------------------------------
    def __add__(self, other) -> "QuRat":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        if self.d == o.d:
            return QuRat(self.n + o.n, self.d)
        return QuRat(self.n * o.d + o.n * self.d, self.d * o.d)

    __radd__ = __add__

    def __sub__(self, other) -> "QuRat":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        if self.d == o.d:
            return QuRat(self.n - o.n, self.d)
        return QuRat(self.n * o.d - o.n * self.d, self.d * o.d)

    def __rsub__(self, other) -> "QuRat":
        return (-self) + other

    def __mul__(self, other) -> "QuRat":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return QuRat(self.n * o.n, self.d * o.d)

    __rmul__ = __mul__

    def __truediv__(self, other) -> "QuRat":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return QuRat(self.n * o.d, self.d * o.n)

    def __neg__(self) -> "QuRat":
        return QuRat(-self.n, self.d, reduce=False)

    def __pow__(self, k: int) -> "QuRat":
        if k < 0:
            return QuRat(self.d ** (-k), self.n ** (-k))
        return QuRat(self.n**k, self.d**k, reduce=False)

    # -- predicates ----------------------------------------------------------
    def is_zero(self) -> bool:
        return not self.n

    def __bool__(self) -> bool:
        return bool(self.n)

    def __eq__(self, other) -> bool:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return self.n == o.n and self.d == o.d

    def __hash__(self) -> int:
        return hash((tuple(self.n.coeffs()), tuple(self.d.coeffs())))

    # -- evaluation / conversion ----------------------------------------------
    def compose(self, val: "QuRat") -> "QuRat":
        """Evaluate this rational function at ``x = val`` (Horner)."""

        def horner(p: fmpq_poly) -> QuRat:
            acc = QuRat.zero()
            for i in range(p.degree(), -1, -1):
                acc = acc * val + p[i]
            return acc

        return horner(self.n) / horner(self.d)

    def as_laurent(self) -> QuLaurent:
        """Convert to a Laurent polynomial; valid iff the reduced denominator
        is a monomial ``x**k`` (raises ``ValueError`` otherwise)."""
        d = self.d
        k = d.degree()
        for i in range(k):
            if d[i] != 0:
                raise ValueError("QuRat.as_laurent: denominator is not a monomial")
        return QuLaurent(self.n / d[k], -k)

    def __repr__(self) -> str:
        return f"QuRat(({self.n}) / ({self.d}))"


# ---------------------------------------------------------------------------
# multivariate Laurent polynomials over Q
# ---------------------------------------------------------------------------

CTX_AZ = fmpq_mpoly_ctx.get(("a", "z"), Ordering.lex)
CTX_QA = fmpq_mpoly_ctx.get(("q", "a"), Ordering.lex)


class MLaurent:
    """A multivariate Laurent polynomial over Q: ``x**off * p`` with ``p`` an
    ``fmpq_mpoly`` (all exponents >= 0) and ``off`` an integer offset vector."""

    __slots__ = ("p", "off", "ctx")

    def __init__(self, p: fmpq_mpoly, off: tuple[int, ...] | None = None):
        self.p = p
        self.ctx = p.context()
        self.off = off if off is not None else (0,) * self.ctx.nvars()

    # -- constructors --------------------------------------------------------
    @classmethod
    def zero(cls, ctx) -> "MLaurent":
        return cls(ctx.from_dict({}))

    @classmethod
    def one(cls, ctx) -> "MLaurent":
        return cls(ctx.from_dict({(0,) * ctx.nvars(): 1}))

    @classmethod
    def monomial(cls, ctx, exps: tuple[int, ...], c=1) -> "MLaurent":
        """``c * prod(x_i**exps[i])`` with arbitrary-sign exponents."""
        return cls(ctx.from_dict({(0,) * ctx.nvars(): fmpq(c)}), tuple(exps))

    @classmethod
    def from_dict(cls, ctx, d: dict) -> "MLaurent":
        """From ``{exponent_tuple: coeff}`` with arbitrary-sign exponents."""
        if not d:
            return cls.zero(ctx)
        n = ctx.nvars()
        mins = tuple(min(e[i] for e in d) for i in range(n))
        shifted = {
            tuple(e[i] - mins[i] for i in range(n)): fmpq(c) for e, c in d.items()
        }
        return cls(ctx.from_dict(shifted), mins)

    # -- helpers -------------------------------------------------------------
    def _shift(self, delta: tuple[int, ...]) -> fmpq_mpoly:
        """``p`` multiplied by the (non-negative) monomial ``x**delta``."""
        if not any(delta):
            return self.p
        return self.p * self.ctx.from_dict({tuple(delta): 1})

    def stripped(self) -> "MLaurent":
        """Canonical form: monomial content moved into the offset."""
        d = self.p.to_dict()
        if not d:
            return MLaurent.zero(self.ctx)
        n = self.ctx.nvars()
        mins = tuple(min(e[i] for e in d) for i in range(n))
        if not any(mins):
            return self
        shifted = {tuple(e[i] - mins[i] for i in range(n)): c for e, c in d.items()}
        return MLaurent(
            self.ctx.from_dict(shifted),
            tuple(o + m for o, m in zip(self.off, mins)),
        )

    @staticmethod
    def _coerce(other, ctx) -> "MLaurent | None":
        if isinstance(other, MLaurent):
            return other
        if isinstance(other, (int, fmpq)):
            return MLaurent(ctx.from_dict({(0,) * ctx.nvars(): fmpq(other)}))
        return None

    # -- arithmetic ----------------------------------------------------------
    def __add__(self, other) -> "MLaurent":
        o = self._coerce(other, self.ctx)
        if o is None:
            return NotImplemented
        if not self.p:
            return o
        if not o.p:
            return self
        off = tuple(min(x, y) for x, y in zip(self.off, o.off))
        return MLaurent(
            self._shift(tuple(x - y for x, y in zip(self.off, off)))
            + o._shift(tuple(x - y for x, y in zip(o.off, off))),
            off,
        )

    __radd__ = __add__

    def __sub__(self, other) -> "MLaurent":
        o = self._coerce(other, self.ctx)
        if o is None:
            return NotImplemented
        return self + (-o)

    def __rsub__(self, other) -> "MLaurent":
        return (-self) + other

    def __mul__(self, other) -> "MLaurent":
        o = self._coerce(other, self.ctx)
        if o is None:
            return NotImplemented
        return MLaurent(self.p * o.p, tuple(x + y for x, y in zip(self.off, o.off)))

    __rmul__ = __mul__

    def __neg__(self) -> "MLaurent":
        return MLaurent(-self.p, self.off)

    def __pow__(self, k: int) -> "MLaurent":
        if k < 0:
            s = self.stripped()
            terms = s.p.to_dict()
            if len(terms) != 1:
                raise ValueError("negative power of a non-monomial MLaurent")
            c = next(iter(terms.values()))  # stripped => the monomial is x**0
            return MLaurent(
                self.ctx.from_dict({(0,) * self.ctx.nvars(): fmpq(c) ** k}),
                tuple(o * k for o in s.off),
            )
        return MLaurent(self.p**k, tuple(o * k for o in self.off))

    def divexact(self, other: "MLaurent") -> "MLaurent":
        """Exact Laurent division; raises ``ValueError`` if not divisible."""
        a, b = self.stripped(), other.stripped()
        q, r = divmod(a.p, b.p)
        if r:
            raise ValueError("MLaurent.divexact: inexact division")
        return MLaurent(q, tuple(x - y for x, y in zip(a.off, b.off)))

    # -- predicates ----------------------------------------------------------
    def is_zero(self) -> bool:
        return not self.p

    def __bool__(self) -> bool:
        return bool(self.p)

    def __eq__(self, other) -> bool:
        o = self._coerce(other, self.ctx)
        if o is None:
            return NotImplemented
        return (self - o).is_zero()

    def __hash__(self) -> int:
        s = self.stripped()
        return hash((s.off, tuple(sorted(s.p.to_dict().items()))))

    # -- presentation --------------------------------------------------------
    def to_dict(self) -> dict[tuple[int, ...], fmpq]:
        """``{absolute_exponent_tuple: coeff}``."""
        return {
            tuple(e + o for e, o in zip(exps, self.off)): c
            for exps, c in self.p.to_dict().items()
        }

    def to_sympy(self, syms: tuple[sp.Symbol, ...]) -> sp.Expr:
        return sp.Add(
            *[
                sp.Rational(str(c)) * sp.Mul(*[s**e for s, e in zip(syms, exps)])
                for exps, c in self.to_dict().items()
            ]
        )

    def __repr__(self) -> str:
        return f"MLaurent(x**{self.off} * ({self.p}))"


# ---------------------------------------------------------------------------
# multivariate rational functions over Q
# ---------------------------------------------------------------------------


class MRat:
    """A rational function ``n / d`` of multivariate Laurent polynomials,
    gcd-reduced, with the denominator offset folded into the numerator (so the
    denominator is a genuine polynomial with non-zero constant part)."""

    __slots__ = ("n", "d")

    def __init__(self, n: MLaurent, d: MLaurent | None = None, *, reduce: bool = True):
        ctx = n.ctx
        if d is None:
            d = MLaurent.one(ctx)
        if not d.p:
            raise ZeroDivisionError("MRat: zero denominator")
        if not n.p:
            n, d = MLaurent.zero(ctx), MLaurent.one(ctx)
        else:
            n, d = n.stripped(), d.stripped()
            if reduce and d.p.total_degree() > 0:
                g = n.p.gcd(d.p)
                if g.total_degree() > 0 or g != 1:
                    n = MLaurent(n.p // g, n.off)
                    d = MLaurent(d.p // g, d.off)
            # fold the denominator offset into the numerator
            n = MLaurent(n.p, tuple(x - y for x, y in zip(n.off, d.off)))
            d = MLaurent(d.p)
        self.n = n
        self.d = d

    # -- constructors --------------------------------------------------------
    @classmethod
    def zero(cls, ctx) -> "MRat":
        return cls(MLaurent.zero(ctx))

    @classmethod
    def one(cls, ctx) -> "MRat":
        return cls(MLaurent.one(ctx))

    @classmethod
    def from_laurent(cls, x: MLaurent) -> "MRat":
        return cls(x)

    # -- coercion ------------------------------------------------------------
    def _coerce(self, other) -> "MRat | None":
        if isinstance(other, MRat):
            return other
        if isinstance(other, MLaurent):
            return MRat(other)
        if isinstance(other, (int, fmpq)):
            return MRat(MLaurent._coerce(other, self.n.ctx))
        return None

    # -- arithmetic ----------------------------------------------------------
    def __add__(self, other) -> "MRat":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        if self.d == o.d:
            return MRat(self.n + o.n, self.d)
        return MRat(self.n * o.d + o.n * self.d, self.d * o.d)

    __radd__ = __add__

    def __sub__(self, other) -> "MRat":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return self + (-o)

    def __mul__(self, other) -> "MRat":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return MRat(self.n * o.n, self.d * o.d)

    __rmul__ = __mul__

    def __truediv__(self, other) -> "MRat":
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return MRat(self.n * o.d, self.d * o.n)

    def __neg__(self) -> "MRat":
        return MRat(-self.n, self.d, reduce=False)

    def __pow__(self, k: int) -> "MRat":
        if k < 0:
            return MRat(self.d ** (-k), self.n ** (-k))
        return MRat(self.n**k, self.d**k, reduce=False)

    # -- predicates / conversion ----------------------------------------------
    def is_zero(self) -> bool:
        return self.n.is_zero()

    def __eq__(self, other) -> bool:
        o = self._coerce(other)
        if o is None:
            return NotImplemented
        return (self.n * o.d - o.n * self.d).is_zero()

    def to_laurent(self) -> MLaurent:
        """Convert to a Laurent polynomial (denominator must reduce away)."""
        return self.n.divexact(self.d)

    def to_sympy(self, syms: tuple[sp.Symbol, ...]) -> sp.Expr:
        return self.n.to_sympy(syms) / self.d.to_sympy(syms)

    def __repr__(self) -> str:
        return f"MRat(({self.n}) / ({self.d}))"


# ---------------------------------------------------------------------------
# the exact (q, a) -> (a, z) HOMFLY conversion on FLINT polynomials
# ---------------------------------------------------------------------------


def _reduce_mod_q(terms: dict[tuple[int, int], fmpq]) -> tuple[dict, dict]:
    """Reduce ``sum c * q**eq * a**ea`` (``eq >= 0``) modulo
    ``q**2 - z*q - 1`` to ``c0(a, z) + c1(a, z) * q``.

    Returns ``(c0, c1)`` as dicts ``{(ea, ez): coeff}``.  The reduction is the
    rewriting ``q**e -> z*q**(e-1) + q**(e-2)`` applied top-down.
    """
    # rows[eq] = {(ea, ez): coeff}
    rows: dict[int, dict[tuple[int, int], fmpq]] = {}
    for (eq, ea), c in terms.items():
        rows.setdefault(eq, {})
        key = (ea, 0)
        rows[eq][key] = rows[eq].get(key, fmpq(0)) + c

    def _acc(row: dict, key: tuple[int, int], c: fmpq) -> None:
        row[key] = row.get(key, fmpq(0)) + c

    for e in range(max(rows, default=0), 1, -1):
        row = rows.pop(e, None)
        if not row:
            continue
        r1 = rows.setdefault(e - 1, {})
        r2 = rows.setdefault(e - 2, {})
        for (ea, ez), c in row.items():
            _acc(r1, (ea, ez + 1), c)  # z * q**(e-1)
            _acc(r2, (ea, ez), c)  # q**(e-2)
    c0 = {k: v for k, v in rows.get(0, {}).items() if v != 0}
    c1 = {k: v for k, v in rows.get(1, {}).items() if v != 0}
    return c0, c1


def qa_to_az(value: MRat) -> MLaurent:
    """Convert an ``MRat`` over ``CTX_QA`` (variables ``q, a``) to an
    ``MLaurent`` over ``CTX_AZ`` (variables ``a, z``), with ``z = q - q**-1``.

    Exact reduction modulo ``q**2 - z*q - 1`` (whose roots are ``q`` and
    ``-q**-1``): write numerator and denominator as ``c0 + c1*q``, invert the
    denominator via the field norm ``d0**2 + d0*d1*z - d1**2`` (the conjugate
    of ``q`` is ``z - q``), and require the residual ``q``-coefficient
    ``n1*d0 - n0*d1`` to vanish -- if it does not, the input is not
    expressible in ``(a, z)`` and a ``ValueError`` signals an upstream bug.
    """
    num, den = value.n.to_dict(), value.d.to_dict()
    # multiply num and den by the same q**s so all q-exponents are >= 0
    s = -min(
        min((e[0] for e in num), default=0), min((e[0] for e in den), default=0), 0
    )
    num = {(e[0] + s, e[1]): c for e, c in num.items()}
    den = {(e[0] + s, e[1]): c for e, c in den.items()}

    n0d, n1d = _reduce_mod_q(num)
    d0d, d1d = _reduce_mod_q(den)

    def build(d: dict) -> MLaurent:
        return MLaurent.from_dict(CTX_AZ, d)

    n0, n1, d0, d1 = build(n0d), build(n1d), build(d0d), build(d1d)
    z = MLaurent.monomial(CTX_AZ, (0, 1))

    p1 = n1 * d0 - n0 * d1
    if not p1.is_zero():
        raise ValueError(
            "qa_to_az: expression is not expressible in (a, z) "
            "(residual q-coefficient != 0) -- upstream bug"
        )
    norm = d0 * d0 + d0 * d1 * z - d1 * d1
    if norm.is_zero():
        raise ValueError("qa_to_az: zero denominator norm")
    p0 = n0 * d0 + n0 * d1 * z - n1 * d1
    return p0.divexact(norm)


# ---------------------------------------------------------------------------
# quantum integers as FLINT objects
# ---------------------------------------------------------------------------


@lru_cache(maxsize=None)
def quantum_int_qu(n: int) -> QuLaurent:
    """``[n]_q`` as a :class:`QuLaurent` in ``q``."""
    if n < 0:
        return -quantum_int_qu(-n)
    if n == 0:
        return QuLaurent.zero()
    return QuLaurent.from_coeffs([1 if k % 2 == 0 else 0 for k in range(2 * n - 1)], -(n - 1))
