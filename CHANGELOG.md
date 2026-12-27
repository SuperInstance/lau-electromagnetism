# Changelog

## 0.2.1

- `magnetic_dipole_axial(m, 0.0)` is ±∞ with the sign of `m` (was +∞ for
  every `m`), matching its formula; NaN for `m = 0`.
- `tangential_e_continuity` / `normal_d_continuity` no longer call an
  infinity equal to a finite value.
- Doc comments: misplaced boundary-condition docs fixed; `agent_field` is
  labelled as an analogy, with its conservation properties stated.
- README rewritten as a reference chapter; new `tests/invariants.rs`;
  `examples/measure.rs`; crates.io metadata (documentation, readme,
  keywords, categories).

## 0.2.0

- Cyclotron radius and frequency work for electrons and protons (they returned
  infinity); helical pitch is per period, `2 pi v / omega`.
- `biot_savart_segment` is exact, also close to the wire.
- Dipole axial field has the same sign on both sides.
- Skin depth holds for poor conductors too.
- Boundary conditions compare relatively, not to `1e-10`.
- Point charges in one place give NaN (field, force) or infinity (potential),
  not zero. Impossible capacitor shapes and empty combinations give NaN.
- Agents with equal ids now interact; `simulate_agent_interactions` takes a slice.
