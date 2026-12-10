# Legacy copies of library sources

Each folder holds the library files as they were before a dated change. These files are
not loaded by `WingPropellerUVLM`. To restore an old version, copy a file over its
counterpart under `src/`.

| Folder | Change | Documentation |
|---|---|---|
| `2026-12-09_theta_chord_slope_convention` | `beam_strain_displacement_matrix` (and `consistent_distributed_element_mass`) used `theta_chord = +dw/dy` (slope) instead of the physical rotation about the chord axis, `-dw/dy` (w down). | `examples/chang_linear_aeroelastic/THETA_CHORD_SIGN_FIX.md` |

To restore the 2026-12-09 change you must also revert the reference comparison in
`test/general_structural_assembly.jl` (the `slope` congruence).
