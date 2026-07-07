"""Command-line interface (guide section 8).

    knots jones        --braid "1 1 1"
    knots homfly       --braid "1 1 1"
    knots sln          --braid "1 1 1" -N 3
    knots colored-jones --braid "1 1 1" --color 3
    knots kauffman     --braid "1 1 1"
    knots all          --braid "1 1 1"

Inputs: ``--braid`` (a braid word) or ``--knot`` (a name in the standard
library, e.g. ``3_1``).  ``--latex`` emits LaTeX; ``--variable`` chooses the
Jones variable (``t``/``A``/``q``).
"""

from __future__ import annotations

import ast

import sympy as sp
import typer

from knots.diagrams.braid import BraidWord
from knots.diagrams.pd import PDCode
from knots.invariants.colored_jones import colored_jones
from knots.invariants.homfly import homfly
from knots.invariants.jones import jones
from knots.invariants.kauffman_f import kauffman_f
from knots.invariants.sl_n import sl_n_via_homfly
from knots.library import braid as lib_braid

app = typer.Typer(add_completion=False, help="Quantum knot polynomial invariants.")


def _diagram(braid: str | None, knot: str | None, pd: str | None = None):
    if braid is not None:
        return BraidWord.parse(braid)
    if knot is not None:
        return lib_braid(knot)
    if pd is not None:
        return PDCode.from_knotatlas(ast.literal_eval(pd))
    raise typer.BadParameter("provide --braid, --knot, or --pd")


def _fmt(poly, latex: bool) -> str:
    expr = poly.canonical().expr if hasattr(poly, "canonical") else sp.sympify(poly)
    return sp.latex(expr) if latex else str(expr)


BraidOpt = typer.Option(None, "--braid", "-b", help="braid word, e.g. '1 1 1' or '1 -2 1'")
KnotOpt = typer.Option(None, "--knot", "-k", help="library knot name, e.g. 3_1")
PdOpt = typer.Option(None, "--pd", help="KnotAtlas PD code, e.g. '[[1,4,2,5],[3,6,4,1],[5,2,6,3]]'")
LatexOpt = typer.Option(False, "--latex", help="emit LaTeX")


@app.command(name="jones")
def jones_cmd(
    braid: str = BraidOpt, knot: str = KnotOpt, pd: str = PdOpt, latex: bool = LatexOpt,
    variable: str = typer.Option("t", "--variable", help="t / A / q"),
) -> None:
    """Jones polynomial."""
    typer.echo(_fmt(jones(_diagram(braid, knot, pd), variable=variable), latex))


@app.command(name="homfly")
def homfly_cmd(braid: str = BraidOpt, knot: str = KnotOpt, pd: str = PdOpt, latex: bool = LatexOpt) -> None:
    """HOMFLY-PT polynomial in (a, z)."""
    typer.echo(_fmt(homfly(_diagram(braid, knot, pd)), latex))


@app.command()
def sln(
    braid: str = BraidOpt, knot: str = KnotOpt, pd: str = PdOpt, latex: bool = LatexOpt,
    n: int = typer.Option(2, "-N", "--N", help="rank parameter N"),
) -> None:
    """sl(N) polynomial in q (unknot normalized to 1)."""
    typer.echo(_fmt(sl_n_via_homfly(_diagram(braid, knot, pd), n), latex))


@app.command(name="colored-jones")
def colored_jones_cmd(
    braid: str = BraidOpt, knot: str = KnotOpt, latex: bool = LatexOpt,
    color: int = typer.Option(3, "--color", "-c", help="color n (rep V_n)"),
) -> None:
    """n-colored Jones polynomial (unknot -> [n]_q).  Requires a braid word."""
    typer.echo(_fmt(colored_jones(_diagram(braid, knot), color), latex))


@app.command()
def kauffman(braid: str = BraidOpt, knot: str = KnotOpt, pd: str = PdOpt, latex: bool = LatexOpt) -> None:
    """Kauffman F (Dubrovnik) polynomial in (a, z)."""
    typer.echo(_fmt(kauffman_f(_diagram(braid, knot, pd)), latex))


@app.command()
def all(  # noqa: A001
    braid: str = BraidOpt, knot: str = KnotOpt, pd: str = PdOpt, latex: bool = LatexOpt,
    color: int = typer.Option(3, "--color", "-c"),
) -> None:
    """Compute all invariants."""
    d = _diagram(braid, knot, pd)
    rows = [
        ("jones", jones(d)),
        ("homfly", homfly(d)),
        ("sl_2", sl_n_via_homfly(d, 2)),
        ("sl_3", sl_n_via_homfly(d, 3)),
        ("sl_4", sl_n_via_homfly(d, 4)),
    ]
    if isinstance(d, BraidWord):  # colored Jones needs a braid (cabling)
        rows.append((f"J_{color}", colored_jones(d, color)))
    rows += [
        ("kauffman_f", kauffman_f(d)),
    ]
    width = max(len(name) for name, _ in rows)
    for name, poly in rows:
        typer.echo(f"{name:<{width}} : {_fmt(poly, latex)}")


def main() -> None:  # pragma: no cover
    app()


if __name__ == "__main__":  # pragma: no cover
    main()
