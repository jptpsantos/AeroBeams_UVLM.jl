# Instructions for work in WingPropellerUVLM

Follow [CODE_STYLE.md](CODE_STYLE.md). It defines the layout, run scripts,
tests, names and notation. The essentials:

- AeroBeams (`src/`, `test/` and `docs/` at the repository root, except the
  WingPropellerUVLM docs pages) is the reference for structure and notation.
  Do not edit it from here.
- Put package code in `src` with `create_*` constructors and `solve!`; cases
  in `examples/<case>`; studies and investigations in `dev/<case>`. A case
  never includes anything from `dev`.
- Run scripts set their parameters at the top; `nothing` keeps the case-file
  value. Do not add environment variables, command-line flags, `main()`
  wrappers or `Pkg.activate`.
- Use `snake_case` functions, `camelCase` descriptive variables, and keep the
  mathematical notation and its basis, time and node subscripts. Use `r` for
  positions and `p` for AeroBeams rotation parameters; keep Euler angles
  distinct from Wiener–Milenković parameters.
- Results must not change in a reorganization, rename or notation edit. Keep
  operation order, tolerances, units, discretization and algorithms. Run the
  suites listed in CODE_STYLE.md; do not edit reference data to make a test
  pass. Regenerate it only for an intended change of results, and say so in
  the commit.
- Update the documentation that describes what you changed: the READMEs under
  `lib/WingPropellerUVLM` and the pages in `docs/src`. `docs/history` holds
  dated records; do not update them.
