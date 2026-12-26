# Changelog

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
