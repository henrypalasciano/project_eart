"""Smoke test: the package imports and reports its version (Appendix C)."""

from __future__ import annotations


def test_import() -> None:
    import knots

    assert knots.__version__ == "0.1.0"
