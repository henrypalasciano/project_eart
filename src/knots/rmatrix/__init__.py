"""Layer 3: explicit R-matrices and quantum traces (sl(N) Route B)."""

from __future__ import annotations

from knots.rmatrix.braid_action import R_matrix, r_inverse_holds, yang_baxter_holds
from knots.rmatrix.sl_n import quantum_trace_of_braid, sl_n_rmatrix

__all__ = [
    "R_matrix",
    "yang_baxter_holds",
    "r_inverse_holds",
    "quantum_trace_of_braid",
    "sl_n_rmatrix",
]
