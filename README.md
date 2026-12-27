# lau-electromagnetism

**Thesis:** textbook classical electromagnetism as small, checkable SI-unit functions — closed-form fields of idealised sources, residuals of Maxwell's equations for values you supply, and a Boris particle pusher — plus a clearly labelled *agent-as-charge analogy* that is not physics.

## 1. Why it exists

**The question.** "What field, force, capacitance or skin depth does the textbook formula give for this idealised geometry, with the signs and edge cases pinned down?" Each function answers one such question with one formula; the tests check those formulas against each other (E = −∇V, segment additivity, limits), not just against themselves.

**What it is not.**

- Not a field solver. There is no mesh, grid, boundary-value solver or time-domain Maxwell integrator. The `maxwell` module only computes *residuals* (LHS − RHS) of Maxwell's equations from divergences/curls **you** supply.
- Not relativistic, not quantum, not radiating. Particles feel prescribed E and B; they produce no fields of their own and do not radiate.
- Not a materials database. Material presets are round textbook numbers, linear and frequency-independent.
- The `agent_field` module is an **analogy, not physics**. It reuses Coulomb's law for "agents" with unit mass. Nothing in it was derived from or validated against behavioural, social, crowd or any other data; it is a toy N-body system.

**Prior art / registry note (crates.io searched 2026-12-27** for "electromagnetism", "maxwell equations", "biot-savart", "electrostatics", "boris pusher"; descriptions below are from the registry listings, not from reading those crates' code):

- `bijli` — electromagnetism simulation: fields, Maxwell's equations, charge dynamics, EM waves. The broadest overlap with this crate.
- `ems` — FDTD electromagnetic field solver compatible with openEMS models; `dualis-em` / `pantometry-em` — Maxwell's equations on a Yee grid. Use these when you need actual time-domain field evolution.
- `cfsem` — quasi-steady electromagnetics with filament Biot–Savart; `oersted` — magnetic field calculations. Use these for serious coil/magnet work.
- `coulomb`, `chematic-ewald` — electrostatics for electrolytes / periodic systems (Ewald sums).
- `use-electromagnetism`, `phieng-electromagnetics` — small helper crates.

This crate's niche is narrower: a readable, tested formula sheet with exact signs and documented failure values.

## 2. Theory

Units are SI throughout. `Vec3 = nalgebra::Vector3<f64>`. k = 1/(4πε₀). Status tags: **[P]** proved (algebra / standard theorem, and the code is that formula), **[T name]** pinned by a sweep test in `tests/invariants.rs` or `tests/regressions.rs`, **[B]** believed, not proved here.

**Constants.** ε₀ = 8.854187817×10⁻¹² F/m and μ₀ = 4π×10⁻⁷ H/m are the *pre-2019* SI values (they differ from CODATA 2018 by ≈5×10⁻¹⁰ relative). Because ε₀ is truncated, ε₀μ₀c² = 1 only to ≈10⁻¹⁰, so identities such as u_E = u_B hold to ~10⁻¹⁰, not to machine precision. k = 1/(4πε₀), Z₀ = μ₀c = √(μ₀/ε₀) to 10⁻⁹. [T t1]

**Coulomb.** `coulomb_force(q1, q2)` is the force **on q2** from q1: F = k q₁q₂/r² · r̂, r̂ pointing from q1 to q2 (positive product ⇒ repulsion). Hence F(1→2) = −F(2→1) and |F| ∝ 1/r². Coincident positions return a NaN vector (force undefined). [P, T t2]

**Superposition.** `electric_field_superposition` is Σᵢ k qᵢ/rᵢ² r̂ᵢ; an empty slice gives the zero vector. A point on any charge gives NaN.

**Potential.** V = kq/r; V(r = 0) = q·∞ (so +∞, −∞, or NaN for q = 0); r < 0 ⇒ NaN. E = −∇V holds for the point charge, checked against `potential_gradient` (central differences, error O(h²)). [P, T t3]

**Gauss (sphere).** `electric_flux_sphere(charges, R)` = Σ q / ε₀ over charges with |position| **strictly** < R, sphere centred at the origin. A charge exactly on the surface is excluded; R ≤ 0 encloses nothing. [T t4]

**Uniform sphere.** V(r) = kQ/r for r ≥ R, kQ(3R² − r²)/(2R³) inside; continuous at r = R, V(0) = 1.5·kQ/R. [P, T t5]

**Line and plane.** E = λ/(2πε₀d), E = σ/(2ε₀) (infinite sources, signed by λ, σ; d is not checked: d = 0 ⇒ ±∞, d < 0 flips the sign).

**Straight segment (Biot–Savart).** For current I from `start` to `end`, unit direction n, point p at perpendicular distance d from the line, and θ₁, θ₂ the angles between n and p − start, p − end:

```text
B = μ₀I/(4πd) · (cos θ₁ − cos θ₂) · φ̂,   φ̂ = n × d̂
```

This is the exact integral. Where cos θ₁ and cos θ₂ nearly cancel (far beyond an end) the code uses the algebraically identical form (1/r₂² − 1/r₁²)/(cos θ₁ + cos θ₂) to avoid cancellation. Zero-length segment ⇒ zero; p on the line outside the segment ⇒ zero; p on the segment ⇒ NaN. Consequences checked: matches 20 000-point quadrature to 10⁻⁶; splitting a segment changes nothing (10⁻⁹); a square loop of side a gives 2√2 μ₀I/(πa) at its centre; a 2×10⁶ m segment matches the infinite wire μ₀I/(2πd) to 10⁻⁹. [P, T t6, biot_savart_matches_quadrature]

**Dipole on axis.** B = (μ₀/4π)·2m/|z|³, the same sign on both sides of the dipole, ±∞ (sign of m) at z = 0, NaN for m = 0 at z = 0. [T t7]

**Lorentz force and cyclotron motion.** F = q(E + v × B); the magnetic part is ⟂ v and does no work. r = mv/(|q|B), ω = |q|B/m (rad/s), T = 2π/ω, so rω = v. q = 0 or B = 0 ⇒ r = ∞; m = 0 ⇒ ω = ∞. `HelicalMotion::compute` uses the speeds you pass (not the particle's velocity); pitch = 2πv∥/ω. [P, T t8, electron_cyclotron_is_finite]

**Boris pusher.** With qm = q/m:

```text
v⁻ = v + qm·E·dt/2;  t = qm·B·dt/2;  s = 2t/(1 + |t|²)
v′ = v⁻ + v⁻ × t;    v⁺ = v⁻ + v′ × s
v_new = v⁺ + qm·E·dt/2;  x_new = x + v_new·dt
```

v⁻ → v⁺ is an exact rotation about B by angle 2·arctan(|t|), so with E = 0 the speed is conserved in exact arithmetic **for any dt** [P]; in floating point the measured relative drift after 10⁴ steps is ≤ 2×10⁻¹² even at ω·dt = 100 [T t9]. The rotation angle per step is 2·arctan(ω dt/2) rather than ω dt, so the gyration lags by ≈(ω dt)³/12 rad per step [P]. With E ≠ 0 energy is only approximately conserved [B]. Mass 0 ⇒ NaN.

**Plane waves.** Propagation is along +x with phase kx − ωt. For every polarisation E ⟂ B, |B| = |E|/c, the Poynting vector S = E × B/μ₀ points along +x, and u_E = ½ε₀E² equals u_B = B²/(2μ₀) to ~10⁻¹⁰ (see Constants). Circular polarisation has constant |E| = E₀. `Handedness::Right` follows the optics convention (clockwise seen by a receiver looking toward the source), which is *left*-handed in the IEEE sense. ⟨I⟩ = E₀²/(2μ₀c); radiation pressure I/c (absorb), 2I/c (reflect), normal incidence. [P, T t10]

**Capacitors and inductors.** C = ε₀κA/d; 4πε₀κab/(b − a); 2πε₀κL/ln(b/a); L = μ₀μᵣN²A/ℓ (long-solenoid approximation, no fringing). Impossible shapes (d ≤ 0; a ∉ [0, b)) ⇒ NaN. Thin spherical/cylindrical shells approach ε₀A/d. Series of capacitors ≤ the smallest; empty series/parallel-inductor list ⇒ NaN, empty parallel/series sum ⇒ 0. `mutual_inductance` assumes the second coil shares the first one's full flux (ideal coupling). [P, T t11]

**Materials.** v = 1/√(εμ), n = √(εᵣμᵣ), so v·n = c; η = √(μ/ε) (conductivity ignored in all three). Skin depth is the exact 1/α for a plane wave in a homogeneous linear medium with real ε, μ, σ:

```text
δ = 1 / ( ω √(με/2) · √(√(1 + x²) − 1) ),   x = σ/(ωε),   ω = 2πf
```

computed as x/√(√(1+x²)+1) to avoid cancellation. Limits: √(2/(ωμσ)) for good conductors, (2/σ)√(ε/μ) for poor ones. σ = 0 or f = 0 ⇒ ∞. [P, T t12, signs_tolerances_and_undefined_points]

**Boundary checks.** `tangential_e_continuity`, `normal_d_continuity` compare to 9 significant digits relative to the larger magnitude. NaN never matches; an infinity matches only the same infinity. The normal-D rule holds only without free surface charge. [T t13]

**Maxwell residuals.** Every residual is LHS − RHS: ∇·E − ρ/ε₀; ∇·B; ∇×E + ∂B/∂t; ∇×B − μ₀J − μ₀ε₀∂E/∂t; E·A − Q/ε₀ (assumes uniform normal E over the area); EMF + dΦ/dt; ∮B·dl − μ₀I − μ₀ε₀dΦ_E/dt. Zero means "satisfied". The `e_field` and `b_field` members of `MaxwellFields` are not read by any method.

**Agent analogy (not physics).** Each agent is a unit-mass point. The force on agent i is (qᵢ·sᵢ)·Σⱼ≠ᵢ k qⱼ/rᵢⱼ² r̂ⱼᵢ, where s is `sensitivity`. Integration is semi-implicit Euler (v += F dt, then x += v dt, all forces from old positions). If all sᵢ are equal the pair forces are equal and opposite, so total momentum is conserved to rounding [P, T t14]; for s = 1 the energy Σ½v² + Σ k qᵢqⱼ/rᵢⱼ is conserved by the continuous dynamics and drifts < 10⁻³ relative in the tested case [T t14, B in general]. With unequal sensitivities Newton's third law fails and momentum is **not** conserved [T t14]; `interaction_energy` ignores sensitivity, so it is then not the potential of the simulated forces.

## 3. Worked examples

Every block below is a doctest (`cargo test --doc`).

**Coulomb.** Two +1 µC charges 1 m apart: F = 8.98755×10⁹ × 10⁻¹² = 8.98755 mN, pushing q2 along +x.

```rust
use lau_electromagnetism::electrostatics::{coulomb_force, PointCharge};
use lau_electromagnetism::Vec3;

let q1 = PointCharge::new(Vec3::zeros(), 1e-6);
let q2 = PointCharge::new(Vec3::new(1.0, 0.0, 0.0), 1e-6);
let f = coulomb_force(&q1, &q2);
assert!((f.x - 8.98755e-3).abs() < 1e-8 && f.y == 0.0);
assert!((f + coulomb_force(&q2, &q1)).norm() < 1e-18); // Newton's third law
```

**Wires.** 1 A at 0.1 m from an infinite wire: μ₀/(2π) × 10 = 2 µT. A 1 m square loop with 2 A, at its centre: 2√2·μ₀·2/π = 16√2×10⁻⁷ ≈ 2.2627 µT.

```rust
use lau_electromagnetism::magnetostatics::*;
use lau_electromagnetism::Vec3;

assert!((infinite_wire_field(1.0, 0.1) - 2e-6).abs() < 1e-15);
let c = [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]
    .map(|(x, y)| Vec3::new(x, y, 0.0));
let b: Vec3 = (0..4)
    .map(|i| biot_savart_segment(&WireElement::new(c[i], c[(i + 1) % 4], 2.0), Vec3::zeros()))
    .sum();
assert!((b.z - 2.2627417e-6).abs() < 1e-12);
```

**Electron gyration.** v = 10⁶ m/s in 1 T: r = mv/(eB) = 5.6856 µm, ω = 1.7588×10¹¹ rad/s. One period in 100 Boris steps brings the electron back near its start.

```rust
use lau_electromagnetism::lorentz::*;
use lau_electromagnetism::{Vec3, ELECTRON_MASS, E_CHARGE};

let r = cyclotron_radius(ELECTRON_MASS, 1e6, -E_CHARGE, 1.0);
let w = cyclotron_frequency(-E_CHARGE, 1.0, ELECTRON_MASS);
assert!((r - 5.6856e-6).abs() < 1e-10 && (w - 1.7588e11).abs() < 1e7);

let b = Vec3::new(0.0, 0.0, 1.0);
let dt = 2.0 * std::f64::consts::PI / w / 100.0;
let mut p = Particle::electron(Vec3::zeros(), Vec3::new(1e6, 0.0, 0.0));
for _ in 0..100 {
    p = p.step_boris(&Vec3::zeros(), &b, dt);
}
assert!((p.speed() - 1e6).abs() < 1e-6);   // speed kept to rounding
assert!(p.position.norm() < 0.01 * r);      // closed orbit to within 1 % of r
```

**Capacitor, wave, skin depth.** A = 1 m², d = 1 mm: C = 8.854 nF, ½CV² at 10 V = 0.4427 µJ. A 1 GHz wave with E₀ = 100 V/m: λ = 0.2998 m, B₀ = 0.33356 µT, ⟨I⟩ = 13.272 W/m². Copper: δ = 9.22 mm at 50 Hz, 65.2 µm at 1 MHz.

```rust
use lau_electromagnetism::{capacitance::*, materials::Material, waves::*};

let cap = ParallelPlateCapacitor::new(1.0, 1e-3);
assert!((cap.capacitance() - 8.854187817e-9).abs() < 1e-18);
assert!((cap.energy(10.0) - 4.4271e-7).abs() < 1e-11);

let w = EMWave::from_frequency(1e9, 100.0);
assert!((w.wavelength - 0.299792458).abs() < 1e-12);
assert!((w.amplitude_b - 3.3356e-7).abs() < 1e-11);
assert!((average_intensity(100.0) - 13.272).abs() < 1e-3);

let cu = Material::copper();
assert!((cu.skin_depth(50.0) - 9.2196e-3).abs() < 1e-6);
assert!((cu.skin_depth(1e6) - 6.5193e-5).abs() < 1e-8);
```

**Agent analogy.** Two like "influence charges" of 10 µ-units at x = ±1 repel; with equal sensitivities the total momentum stays zero.

```rust
use lau_electromagnetism::agent_field::{simulate_agent_interactions, Agent};
use lau_electromagnetism::Vec3;

let mut a = vec![
    Agent::new("a", Vec3::new(-1.0, 0.0, 0.0), 1e-5, 1.0),
    Agent::new("b", Vec3::new(1.0, 0.0, 0.0), 1e-5, 1.0),
];
simulate_agent_interactions(&mut a, 1e-2, 100);
assert!(a[1].position.x > 1.0 && a[0].position.x < -1.0);
assert!((a[0].velocity + a[1].velocity).norm() < 1e-15);
```

**Measured numbers** (single run, `cargo run --release --example measure`, ProArt WSL2 x86_64, rustc 1.93.1, 2026-12-27):

| What | Input | Result |
|---|---|---|
| `step_boris` | electron, 10⁶ m/s, 1 T, 100 steps/turn, 10⁷ steps | 78.8 M steps/s; speed drift 9.7×10⁻¹³ rel.; after 10⁵ turns the position is 4.2 µm from start (orbit radius 5.7 µm) — the phase lag above, accumulated |
| `biot_savart_segment` | 2 m segment, 10⁷ points | 34.8 M calls/s |
| `simulate_agent_interactions` | N = 100, 200 steps | ≈20 000 steps/s (O(N²), allocates per agent per step) |

Rates are one run on one machine; treat them as orders of magnitude.

## 4. API guide

Install:

```toml
[dependencies]
lau-electromagnetism = "0.2.1"
```

All functions are pure and allocation-free unless noted; costs are O(1) unless noted. **No library function panics** on numeric input (a closure you pass to `potential_gradient` can, of course); failures are NaN/∞ as listed. All structs derive `Debug, Clone, Serialize, Deserialize`.

| Group | Signatures (abridged to the essentials) | Failure values |
|---|---|---|
| `vector` | `unit_vector(from: Vec3, to: Vec3) -> Vec3`, `distance(a: Vec3, b: Vec3) -> f64`, `cross(&Vec3, &Vec3) -> Vec3`, `dot(&Vec3, &Vec3) -> f64` | `unit_vector` of coincident points = zero vector |
| `constants` | `EPSILON_0, MU_0, C, K_COULOMB, E_CHARGE, ELECTRON_MASS, PROTON_MASS, BOLTZMANN, Z_0: f64`; `verify_speed_of_light() -> bool` | — |
| `electrostatics` | `PointCharge::new(Vec3, f64)`; `coulomb_force(&PointCharge, &PointCharge) -> Vec3`; `electric_field_point(&PointCharge, Vec3) -> Vec3`; `electric_field_superposition(&[PointCharge], Vec3) -> Vec3` (O(n)); `electric_flux_sphere(&[PointCharge], f64) -> f64`, `enclosed_charge(..)` (O(n)); `electric_field_line_charge(λ, d) -> f64`; `electric_field_plane_charge(σ) -> f64` | coincident points ⇒ NaN vector; d = 0 ⇒ ±∞ |
| `potential` | `scalar_potential_point_charge(q, r) -> f64`; `scalar_potential_superposition(&[(Vec3, f64)], Vec3) -> f64`; `potential_charged_sphere(q, r, R)`; `potential_energy_pair(q1, q2, r)`; `potential_difference(v_b, v_a)`; `e_field_from_potential_1d(dv_dx)`; `work_from_potential(q, ΔV)`; `poisson_equation(∇²V, ρ)`, `laplace_equation(∇²V)`; `potential_gradient(&dyn Fn(Vec3) -> f64, Vec3, h) -> Vec3` (6 calls) | r = 0 ⇒ q·∞; r < 0 ⇒ NaN; h = 0 ⇒ NaN |
| `magnetostatics` | `WireElement::new(start, end, current)`, `.direction()`, `.length()`, `.midpoint()`; `biot_savart_segment(&WireElement, Vec3) -> Vec3`; `infinite_wire_field(I, d)`; `loop_center_field(I, R)`; `amperes_law_circular(I, _r)`; `magnetic_dipole_axial(m, z)`; `solenoid_field(n, I)` | point on segment ⇒ NaN; d or R = 0 ⇒ ∞; dipole z = 0 ⇒ m·∞ |
| `lorentz` | `lorentz_force(q, &E, &B, &v)`, `electric_force(q, &E)`, `magnetic_force(q, &v, &B)`; `cyclotron_radius(m, v, q, B)`, `cyclotron_frequency(q, B, m)`, `cyclotron_period(q, B, m)`; `Particle::{new, electron, proton}`, `.step_boris(&E, &B, dt) -> Particle`, `.kinetic_energy()`, `.speed()`; `HelicalMotion::compute(&Particle, B, v_perp, v_par)` | q·B = 0 ⇒ r, T = ∞; m = 0 ⇒ ω = ∞, Boris NaN |
| `maxwell` | `MaxwellFields { e_field, b_field, j_current, rho, d_e_dt, d_b_dt }` with `gauss_law_divergence(div_e)`, `gauss_magnetism(div_b)`, `faradays_law(curl_e)`, `ampere_maxwell_law(curl_b)`; `gauss_law_integral(E, A, Q)`, `faradays_law_integral(emf, dΦ)`, `amperes_law_integral(circ, I, dΦ_E)`; `displacement_current(dE/dt)`, `induced_emf(dΦ)`, `magnetic_flux(B, A)` | residuals: 0 = satisfied |
| `waves` | `EMWave::{from_frequency(f, E0), from_wavelength(λ, E0)}`, `.angular_frequency()`, `.wave_number()`, `.period()`, `.verify_eb_ratio()`, `.e_field(x, t, &Polarization)`, `.b_field(..)`; `Polarization::{LinearY, LinearZ, Circular(Handedness)}`; `poynting_vector(&E, &B)`, `average_intensity(E0)`, `electric_energy_density(E)`, `magnetic_energy_density(B)`, `total_energy_density(E, B)`, `radiation_pressure_absorb(I)`, `radiation_pressure_reflect(I)`, `verify_equal_energy_densities(E, B)` | f = 0 ⇒ λ = ∞; B₀ = 0 ⇒ `verify_eb_ratio` false |
| `capacitance` | `ParallelPlateCapacitor::{new, with_dielectric}` `.capacitance() .energy(V) .electric_field(V) .charge(V)`; `SphericalCapacitor::new(a, b)`, `CylindricalCapacitor::new(a, b, L)` `.capacitance()`; `SolenoidInductor::{new, with_core}` `.inductance() .energy(I) .magnetic_field(I) .mutual_inductance(N2)`; `capacitors_series/parallel(&[f64])`, `inductors_series/parallel(&[f64])` (O(n)); `capacitor_energy(C, V)`, `inductor_energy(L, I)` | bad shape ⇒ NaN; empty reciprocal sum ⇒ NaN; ℓ = 0 ⇒ ∞ |
| `materials` | `Material::new(name, εᵣ, μᵣ, σ)` (allocates the name); presets `vacuum, air, glass, water, copper, iron, teflon`; `.permittivity() .permeability() .wave_speed() .refractive_index() .intrinsic_impedance() .wavelength_in_material(λ0) .skin_depth(f) .is_dielectric() .is_conductor()`; `displacement_field(ε, E)`, `magnetization(μᵣ, H)`, `b_from_h(μᵣ, H)`, `polarization(εᵣ, E)`, `tangential_e_continuity(a, b) -> bool`, `normal_d_continuity(ε1, E1n, ε2, E2n) -> bool` | σ or f = 0 ⇒ δ = ∞ |
| `agent_field` (analogy) | `Agent::new(id: &str, Vec3, q, s)`, `.as_charge()`, `.field_at(Vec3)`, `.force_from(&Agent)`, `.total_field(&[Agent])` (O(n), skips equal ids), `.apply_field(Vec3, dt)`, `.step(dt)`; `FieldMap::new(agents, min, max, res)`, `.field_at(Vec3)`, `.potential_at(Vec3)` (O(n)); `simulate_agent_interactions(&mut [Agent], dt, steps)` (O(steps·n²), allocates); `interaction_energy(&Agent, &Agent)`, `total_interaction_energy(&[Agent])` (O(n²)) | coincident agents ⇒ NaN that spreads to all |

## 5. Honest limitations

- Idealised geometry only: infinite lines/planes/wires, long solenoids without fringing, point dipoles, vacuum plane waves at normal incidence.
- Linear, isotropic, frequency-independent, real-valued materials. Presets are approximate (e.g. iron μᵣ = 5000 is a single number for a strongly nonlinear, hysteretic material; copper εᵣ = 1 is a placeholder). `is_dielectric` (σ < 10⁻¹⁰ S/m) and `is_conductor` (σ > 10³ S/m) are arbitrary thresholds.
- Wave speed, refractive index and impedance ignore conductivity.
- Pre-2019 ε₀, μ₀ (≈5×10⁻¹⁰ relative difference from CODATA 2018).
- No relativistic correction in the Lorentz force or Boris pusher; no radiation reaction.
- `electric_flux_sphere` only for origin-centred spheres; on-surface charges excluded.
- `FieldMap::bounds_min/bounds_max/resolution` and `MaxwellFields::e_field/b_field` are stored but unused.
- `Agent::total_field` excludes by id while `simulate_agent_interactions` excludes by index; agents sharing an id therefore interact in the simulation but not in `total_field`.
- The agent model uses `K_COULOMB` (~9×10⁹) as its coupling; "influence charges" of order 1 give enormous accelerations. Choose ~10⁻⁵ for unit-scale motion.
- MSRV is not declared: the locked dependency tree needs ≥ 1.71 (syn, quote) but no toolchain of that version was tested; the crate is tested on rustc 1.93.1.

## 6. Interconnections

Inside the crate, `agent_field` is built on `electrostatics` and `potential`; `lorentz` consumes any `Vec3` E and B, so fields from `electrostatics`, `magnetostatics` or `waves` can drive `Particle::step_boris`. `materials::Material::permittivity()` feeds `capacitance` as κε₀.

## Not this? Look next

- **You need fields that evolve in time on a grid** (antennas, cavities, scattering): look at `ems` or `dualis-em`, because this crate has no field solver, only residual checks.
- **You need accurate coil, magnet or plasma-device fields** (inductance matrices, filamentised conductors, Grad–Shafranov): look at `cfsem`, because this crate only has single straight segments and textbook idealisations.
- **You need electrostatics of many particles in periodic boxes** (molecular simulation): look at `chematic-ewald` or `coulomb`, because direct O(n²) summation here does not handle periodicity or long-range convergence.
- **You want a broader EM simulation library** with charge dynamics: compare `bijli`.

## Goes with

- **Field → particle recipe:** `electrostatics::electric_field_superposition(&[PointCharge], Vec3) -> Vec3` and `magnetostatics::biot_savart_segment(&WireElement, Vec3) -> Vec3` → `lorentz::Particle::step_boris(&Vec3, &Vec3, f64) -> Particle`. The shared type is `Vec3 = nalgebra::Vector3<f64>`; positions and velocities come from, and go back to, any `nalgebra` 0.33 code.
- **Persist/plot recipe:** `Particle`, `PointCharge`, `WireElement`, `Material`, `Agent` → `serde` (e.g. `serde_json::to_string`) → your plotting tool. `Vec3` serialises as a 3-element array via nalgebra's `serde-serialize` feature.

## 7. References

- J. D. Jackson, *Classical Electrodynamics*, 3rd ed., Wiley, 1999 (Biot–Savart, skin depth, plane waves, polarisation conventions).
- D. J. Griffiths, *Introduction to Electrodynamics*, 4th ed., Cambridge University Press, 2017 (Coulomb, Gauss, capacitors, boundary conditions).
- J. P. Boris, "Relativistic plasma simulation — optimization of a hybrid code", *Proc. 4th Conf. Numerical Simulation of Plasmas*, 1970 (Boris pusher).
- H. Qin, S. Zhang, J. Xiao, J. Liu, Y. Sun, W. M. Tang, "Why is Boris algorithm so good?", *Physics of Plasmas* 20, 084503, 2013 (volume preservation, phase error).
- P. J. Mohr, B. N. Taylor, D. B. Newell, "CODATA recommended values of the fundamental physical constants: 2006", *Rev. Mod. Phys.* 80, 2008 (pre-2019 ε₀, μ₀).
- IEEE Std 145-2013, *Definitions of Terms for Antennas* (IEEE handedness convention).

## Help improve / expand

Small, scoped tasks, each with a done-check:

- **Dipole off-axis field** — add `magnetic_dipole_field(m: Vec3, r: Vec3) -> Vec3` in `src/magnetostatics.rs`; invariant: on the axis it equals `magnetic_dipole_axial`, and a small square loop (via `biot_savart_segment`) far away matches it to 10⁻⁴. Done: `cargo test --test invariants` passes with the new test.
- **Agent id/index consistency** — make `Agent::total_field` and `simulate_agent_interactions` agree on who is "self" (`src/agent_field.rs`); test that two agents with the same id interact identically in both. Done: `cargo test` all green.
- **Boris phase-error test** — pin the lag 2·arctan(ω dt/2) − ω dt per step in `tests/invariants.rs` over ω dt ∈ [10⁻³, 1]. Done: new test passes to 10⁻¹².
- **MSRV** — verify a build on rustc 1.71 and add `rust-version = "1.71"` to `Cargo.toml`. Done: `cargo +1.71 test` passes.

## License

MIT. See `CHANGELOG.md` for version history.
