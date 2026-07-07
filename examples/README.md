# Examples

- **`trefoil_homfly_walkthrough.py`** — reproduces, step by step, the
  HOMFLY-via-MOY-webs computation for the right-handed trefoil (guide §6.2.3):
  the eight states of `σ₁³`, their grouping by number of `H`-resolutions, the
  assembled bracket `q³[N]² + (1 − q² − q⁻²)[N][N−1]`, the unknot normalization,
  and the final `−a⁻⁴ + 2a⁻² + a⁻²z²`.  Run with `uv run python
  examples/trefoil_homfly_walkthrough.py`.

- **`jones_table.py`** — prints a table of Jones polynomials for the standard
  library knots, mirroring the kind of table in the guide.

A Jupyter notebook version of the trefoil walkthrough,
`trefoil_homfly_walkthrough.ipynb`, is generated from the script.
