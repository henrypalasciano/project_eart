"""Closed-web evaluation (guide section 5.7): thin re-export of the reducer."""

from __future__ import annotations

from knots.webs.reductions import WebReductionError, evaluate_web, reduce_step

__all__ = ["evaluate_web", "reduce_step", "WebReductionError"]
