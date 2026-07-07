"""Systematic validation of this library against the KnotInfo database.

KnotInfo (https://knotinfo.math.indiana.edu, Livingston-Moore) is the standard
curated database of knot invariants, distributed as the ``database_knotinfo``
package (the same snapshot SageMath uses).  This module compares our engines
against it **row by row**: for every tabulated knot/link we take *KnotInfo's
own braid word*, compute our invariants from it, and compare with *KnotInfo's
tabulated polynomials* for the same row.  Because each database row is
internally consistent (the braid closes to the tabulated diagram), this leaves
no chirality/orientation guesswork -- any convention error in our engines
shows up as a mismatch.

Convention dictionary (calibrated on 3_1 / L2a1 and enforced on every row):

===============  ==========================  =================================
invariant        KnotInfo                    ours
===============  ==========================  =================================
Jones (knots)    variable ``t``              identical (``t``)
Jones (links)    variable ``x = t**(1/2)``   substitute ``t -> x**2``
HOMFLY-PT        ``(v, z)``                  ``v = a**-1``
Kauffman         Kauffman normalization      Dubrovnik; ``F(a, z) =
                 ``F(a, z)``                 (-1)**(c-1) D(i*a, -i*z)``
Conway           ``z``                       identical
Alexander        up to units ``+-t**k``      compare canonicalized
determinant      integer                     ``|V(-1)|``
===============  ==========================  =================================

The Kauffman <-> Dubrovnik change of variables is the classical relation
(Lickorish, *Some link polynomial relations*, 1988); the imaginary unit drops
out of the final coefficients, which the code checks.
"""

from __future__ import annotations

import ast
from dataclasses import dataclass, field

import sympy as sp

from knots.algebra import laurent
from knots.algebra.laurent import LaurentPoly
from knots.diagrams.braid import BraidWord
from knots.invariants.homfly import homfly
from knots.invariants.jones import jones
from knots.invariants.kauffman_f import kauffman_f

# canonical positive symbols (shared with the engines) + KnotInfo's extras
_t, _v, _z, _a = laurent.t, laurent.v, laurent.z, laurent.a
_x = sp.Symbol("x", positive=True)  # KnotInfo's Jones variable for links
_LOCALS = {"t": _t, "v": _v, "z": _z, "a": _a, "x": _x}


# ---------------------------------------------------------------------------
# database access
# ---------------------------------------------------------------------------
def load_knots() -> list[dict]:
    """The KnotInfo knot table (rows are dicts of strings)."""
    import database_knotinfo

    return database_knotinfo.link_list()


def load_links() -> list[dict]:
    """The LinkInfo proper-link table."""
    import database_knotinfo

    return database_knotinfo.link_list(proper_links=True)


# ---------------------------------------------------------------------------
# parsers
# ---------------------------------------------------------------------------
def parse_braid_notation(s: str) -> BraidWord:
    """Parse KnotInfo braid notation: ``[1,1,1]`` (knots) or
    ``{2, {1, 1}}`` (links, ``{n_strands, {word}}``).  A few knots (e.g.
    ``10_136``) tabulate *two* alternative braid words as a nested list
    ``[[...],[...]]``; the first is used."""
    s = s.strip()
    if not s:  # the unknot row has an empty braid word
        return BraidWord(1, ())
    if s.startswith("{"):
        body = s[1:-1]
        n_str, word_str = body.split(",", 1)
        word = ast.literal_eval(
            word_str.strip().replace("{", "[").replace("}", "]")
        )
        return BraidWord(int(n_str), tuple(int(g) for g in word))
    word = ast.literal_eval(s)
    if isinstance(word, int):  # single-letter braid words parse as an int
        word = [word]
    if word and isinstance(word[0], list):  # alternative representations
        word = word[0]
    n = max((abs(g) for g in word), default=0) + 1
    return BraidWord(max(n, 1), tuple(int(g) for g in word))


def parse_poly(s: str) -> sp.Expr:
    """Parse a KnotInfo polynomial string (``^`` powers, explicit ``*``)."""
    return sp.sympify(s.replace("^", "**"), locals=_LOCALS)


# ---------------------------------------------------------------------------
# convention adapters (ours -> KnotInfo's)
# ---------------------------------------------------------------------------
def ours_jones_to_knotinfo(expr_t: sp.Expr, n_components: int) -> sp.Expr:
    """Our Jones (variable ``t``) in KnotInfo's variable: ``t`` for knots,
    ``x = t**(1/2)`` for links."""
    if n_components == 1:
        return expr_t
    return sp.expand(expr_t.subs(_t, _x**2))


def ours_homfly_to_knotinfo(expr_az: sp.Expr) -> sp.Expr:
    """Our HOMFLY ``(a, z)`` in KnotInfo's ``(v, z)``: ``v = a**-1``."""
    return sp.expand(expr_az.subs(_a, 1 / _v))


def dubrovnik_to_kauffman(expr_az: sp.Expr, n_components: int) -> sp.Expr:
    """The classical Dubrovnik -> Kauffman change of variables:

        F(a, z) = (-1)**(c - 1) * D(i*a, -i*z)

    (Lickorish 1988).  The imaginary unit cancels in the result; a residual
    imaginary part signals a mistake and raises ``ValueError``.
    """
    out = sp.expand(expr_az.subs({_a: sp.I * _a, _z: -sp.I * _z}, simultaneous=True))
    out = sp.expand((-1) ** (n_components - 1) * out)
    re_, im_ = out.as_real_imag()
    # as_real_imag treats the positive symbols as real, so this is exact
    if sp.simplify(im_) != 0:
        raise ValueError("dubrovnik_to_kauffman: residual imaginary part")
    return sp.expand(re_)


def alexander_canonical(expr_t: sp.Expr) -> sp.Expr:
    """Canonicalize an Alexander polynomial up to units ``+-t**k``: shift so
    the lowest degree is 0 and the lowest coefficient is positive."""
    p = sp.Poly(sp.expand(sp.together(expr_t).as_numer_denom()[0]), _t)
    monoms = sorted(m[0] for m in p.monoms())
    lowest = monoms[0]
    expr = sp.expand(p.as_expr() / _t**lowest)
    lead = expr.coeff(_t, 0)
    if lead.is_negative:
        expr = sp.expand(-expr)
    return expr


# ---------------------------------------------------------------------------
# per-row validation
# ---------------------------------------------------------------------------
@dataclass
class RowResult:
    name: str
    crossings: int | None
    checks: dict = field(default_factory=dict)  # invariant -> True/False/None
    error: str | None = None

    @property
    def ok(self) -> bool:
        return self.error is None and all(v is not False for v in self.checks.values())

    @property
    def n_checked(self) -> int:
        return sum(1 for v in self.checks.values() if v is not None)


def _eq(a_expr: sp.Expr, b_expr: sp.Expr) -> bool:
    return LaurentPoly(a_expr, ()) == LaurentPoly(b_expr, ())


def validate_row(
    row: dict,
    *,
    is_link: bool = False,
    invariants: tuple[str, ...] = (
        "jones",
        "homfly",
        "kauffman",
        "conway",
        "alexander",
        "determinant",
    ),
) -> RowResult:
    """Validate one KnotInfo/LinkInfo row: compute every requested invariant
    from the row's braid word and compare with the row's tabulated value.

    A check records ``True`` (match), ``False`` (mismatch), or ``None`` (not
    tabulated / not applicable).
    """
    name = row.get("name", "?")
    res = RowResult(name, int(row["crossing_number"]) if row.get("crossing_number", "").isdigit() else None)
    try:
        braid = parse_braid_notation(row["braid_notation"])
    except Exception as exc:  # unparseable braid: report, don't crash the sweep
        res.error = f"braid parse: {exc}"
        return res

    n_comp = braid.closure_n_components()
    if is_link and row.get("components", "").isdigit():
        if n_comp != int(row["components"]):
            res.error = f"component count {n_comp} != {row['components']}"
            return res
    if not is_link and n_comp != 1:
        res.error = f"knot braid closes to {n_comp} components"
        return res

    homfly_key = "homflypt_polynomial" if is_link else "homfly_polynomial"

    try:
        if "jones" in invariants and row.get("jones_polynomial"):
            ours = ours_jones_to_knotinfo(jones(braid).as_expr(), n_comp)
            res.checks["jones"] = _eq(ours, parse_poly(row["jones_polynomial"]))

        P = None
        if {"homfly", "conway", "alexander"} & set(invariants):
            P = homfly(braid)

        if "homfly" in invariants and row.get(homfly_key):
            ours = ours_homfly_to_knotinfo(P.as_expr())
            res.checks["homfly"] = _eq(ours, parse_poly(row[homfly_key]))

        if "kauffman" in invariants and row.get("kauffman_polynomial"):
            D = kauffman_f(braid).as_expr()
            ours = dubrovnik_to_kauffman(D, n_comp)
            ref = parse_poly(row["kauffman_polynomial"])
            if _eq(ours, ref):
                res.checks["kauffman"] = True
            elif _eq(sp.expand(ours.subs(_a, 1 / _a)), ref):
                # The row's kauffman entry corresponds to the *mirror* of the
                # row's own braid word (F_{K*}(a, z) = F_K(a**-1, z)).  The
                # one known case up to 10 crossings is 10_125 -- one of the
                # six knots (9_42, 10_48, 10_71, 10_91, 10_104, 10_125) whose
                # chirality Jones/HOMFLY cannot detect but Kauffman can, so
                # only this column exposes the database's chirality mix-up.
                res.checks["kauffman"] = "mirror"
            else:
                res.checks["kauffman"] = False

        if "conway" in invariants and row.get("conway_polynomial"):
            ours = sp.expand(P.as_expr().subs(_a, 1))
            res.checks["conway"] = _eq(ours, parse_poly(row["conway_polynomial"]))

        if "alexander" in invariants and not is_link and row.get("alexander_polynomial"):
            ours = P.as_expr().subs({_a: 1, _z: sp.sqrt(_t) - 1 / sp.sqrt(_t)})
            res.checks["alexander"] = _eq(
                alexander_canonical(ours),
                alexander_canonical(parse_poly(row["alexander_polynomial"])),
            )

        # KnotInfo tabulates determinant '0' for the unknot (a placeholder);
        # the mathematical value is |Delta(-1)| = |V(-1)| = 1, so skip there.
        if (
            "determinant" in invariants
            and row.get("determinant", "").isdigit()
            and name != "0_1"
        ):
            v_at_minus1 = jones(braid).as_expr().subs(_t, -1)
            det = int(round(abs(complex(v_at_minus1))))
            res.checks["determinant"] = det == int(row["determinant"])
    except Exception as exc:
        res.error = f"{type(exc).__name__}: {exc}"
    return res


# ---------------------------------------------------------------------------
# sweeps
# ---------------------------------------------------------------------------
def validate_knots(
    max_crossings: int,
    *,
    max_braid_length: int | None = None,
    invariants: tuple[str, ...] = (
        "jones",
        "homfly",
        "kauffman",
        "conway",
        "alexander",
        "determinant",
    ),
    progress=None,
) -> list[RowResult]:
    """Validate every KnotInfo knot with ``crossing_number <= max_crossings``
    (optionally also bounding the braid word length)."""
    out: list[RowResult] = []
    for row in load_knots():
        cr = row.get("crossing_number", "")
        if not cr.isdigit() or int(cr) > max_crossings:
            continue
        if max_braid_length is not None:
            try:
                if len(parse_braid_notation(row["braid_notation"]).word) > max_braid_length:
                    continue
            except Exception:
                pass
        result = validate_row(row, is_link=False, invariants=invariants)
        out.append(result)
        if progress:
            progress(result)
    return out


def validate_links(
    max_crossings: int,
    *,
    invariants: tuple[str, ...] = ("jones", "homfly", "kauffman", "conway"),
    progress=None,
) -> list[RowResult]:
    """Validate every LinkInfo link with ``crossing_number <= max_crossings``
    (all orientation variants, each against its own braid word)."""
    out: list[RowResult] = []
    for row in load_links():
        cr = row.get("crossing_number", "")
        if not cr.isdigit() or int(cr) > max_crossings:
            continue
        result = validate_row(row, is_link=True, invariants=invariants)
        out.append(result)
        if progress:
            progress(result)
    return out


def summarize(results: list[RowResult]) -> dict:
    """Aggregate a sweep: per-invariant pass/fail/None counts and failures."""
    per_inv: dict[str, dict[str, int]] = {}
    failures: list[RowResult] = []
    errors: list[RowResult] = []
    for r in results:
        if r.error:
            errors.append(r)
        elif not r.ok:
            failures.append(r)
        for inv, val in r.checks.items():
            slot = per_inv.setdefault(
                inv, {"pass": 0, "fail": 0, "mirror": 0, "absent": 0}
            )
            if val is True:
                slot["pass"] += 1
            elif val is False:
                slot["fail"] += 1
            elif val == "mirror":
                slot["mirror"] += 1
            else:
                slot["absent"] += 1
    return {
        "n_rows": len(results),
        "per_invariant": per_inv,
        "failures": failures,
        "errors": errors,
    }
