"""Phase 9: CLI smoke tests (guide section 8)."""

from __future__ import annotations

import sympy as sp
from typer.testing import CliRunner

from knots.algebra.laurent import sympify_poly
from knots.cli import app

runner = CliRunner()


def _out(*args: str) -> str:
    result = runner.invoke(app, list(args))
    assert result.exit_code == 0, result.output
    return result.output.strip()


def test_cli_jones_trefoil():
    out = _out("jones", "--braid", "1 1 1")
    assert sp.expand(sympify_poly(out) - sympify_poly("-t**4 + t**3 + t")) == 0


def test_cli_homfly_by_knot_name():
    out = _out("homfly", "--knot", "4_1")
    assert sp.expand(sympify_poly(out) - sympify_poly("a**2 + a**-2 - 1 - z**2")) == 0


def test_cli_sln():
    out = _out("sln", "--braid", "1 1 1", "-N", "2")
    assert sp.expand(sympify_poly(out) - sympify_poly("-q**-8 + q**-6 + q**-2")) == 0


def test_cli_all_runs():
    out = _out("all", "--knot", "3_1")
    for label in ("jones", "homfly", "sl_2", "sl_3", "kauffman_f"):
        assert label in out


def test_cli_latex_flag():
    out = _out("jones", "--braid", "1 1 1", "--latex")
    assert "t^{" in out or "t^" in out  # LaTeX exponent formatting


def test_cli_pd_input():
    # left-handed trefoil PD code -> left-handed Jones -t^-4 + t^-3 + t^-1
    out = _out("jones", "--pd", "[[1,4,2,5],[3,6,4,1],[5,2,6,3]]")
    assert sp.expand(sympify_poly(out) - sympify_poly("-t**-4 + t**-3 + t**-1")) == 0
