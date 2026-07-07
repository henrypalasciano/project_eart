# Examples

- **`knotinfo_validation.ipynb`** — the executed **external validation
  report**: every invariant computed by this library, checked systematically
  against the KnotInfo/LinkInfo database (all 250 knots up to 10 crossings ×
  {Jones, HOMFLY, Kauffman, Conway, Alexander, determinant}; all 140 link rows
  up to 8 crossings), plus the Rosso–Jones literature check for the colored
  Jones polynomial and the FLINT-engine performance appendix.  Rebuild with
  `uv run --extra validation --with nbformat --with nbclient --with ipykernel
  python scripts/build_validation_notebook.py`.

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
