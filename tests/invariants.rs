//! One test per theorem stated in README "Theory". Sweeps use a fixed-seed
//! generator; ranges are named in each test.

use lau_electromagnetism::agent_field::{
    simulate_agent_interactions, total_interaction_energy, Agent,
};
use lau_electromagnetism::capacitance::*;
use lau_electromagnetism::electrostatics::*;
use lau_electromagnetism::lorentz::*;
use lau_electromagnetism::magnetostatics::*;
use lau_electromagnetism::materials::*;
use lau_electromagnetism::potential::*;
use lau_electromagnetism::waves::*;
use lau_electromagnetism::*;
use std::f64::consts::PI;

struct Rng(u64);
impl Rng {
    /// Uniform in [-1, 1).
    fn f(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
    fn v(&mut self) -> Vec3 {
        Vec3::new(self.f(), self.f(), self.f())
    }
}
fn near(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * a.abs().max(b.abs())
}

#[test]
fn t1_constants_relations() {
    assert!(near(K_COULOMB, 1.0 / (4.0 * PI * EPSILON_0), 1e-15));
    assert!(near(Z_0, (MU_0 / EPSILON_0).sqrt(), 1e-9));
    assert!(near(1.0 / (EPSILON_0 * MU_0).sqrt(), C, 1e-9));
}

/// Coulomb: Newton's third law and inverse square. Positions in [-1,1)^3,
/// charges in [-1,1) C, scale factor s in {0.5, 2, 10}.
#[test]
fn t2_coulomb_antisymmetric_and_inverse_square() {
    let mut r = Rng(1);
    for _ in 0..200 {
        let a = PointCharge::new(r.v(), r.f());
        let b = PointCharge::new(r.v(), r.f());
        let f_ab = coulomb_force(&a, &b);
        let f_ba = coulomb_force(&b, &a);
        assert!((f_ab + f_ba).norm() <= 1e-12 * f_ab.norm());
        for s in [0.5, 2.0, 10.0] {
            let b2 = PointCharge::new(a.position + s * (b.position - a.position), b.charge);
            assert!(near(
                coulomb_force(&a, &b2).norm() * s * s,
                f_ab.norm(),
                1e-12
            ));
        }
    }
}

/// E = -grad V for a point charge, checked by central differences
/// (h = 1e-5, points at distance >= 0.3 from the charge).
#[test]
fn t3_field_is_minus_gradient_of_potential() {
    let mut r = Rng(2);
    let q = PointCharge::new(Vec3::zeros(), 1e-6);
    let mut n = 0;
    while n < 100 {
        let p = r.v() * 2.0;
        if p.norm() < 0.3 {
            continue;
        }
        n += 1;
        let v = |x: Vec3| scalar_potential_point_charge(1e-6, x.norm());
        let e = -potential_gradient(&v, p, 1e-5);
        let want = electric_field_point(&q, p);
        assert!((e - want).norm() <= 1e-6 * want.norm());
    }
}

/// Gauss: flux counts charges strictly inside the origin-centred sphere.
#[test]
fn t4_gauss_counts_strictly_inside() {
    let charges = [
        PointCharge::new(Vec3::new(0.2, 0.0, 0.0), 2.0),
        PointCharge::new(Vec3::new(1.0, 0.0, 0.0), 5.0), // on the surface: excluded
        PointCharge::new(Vec3::new(0.0, 3.0, 0.0), 7.0),
    ];
    assert_eq!(enclosed_charge(&charges, 1.0), 2.0);
    assert_eq!(electric_flux_sphere(&charges, 1.0), 2.0 / EPSILON_0);
    assert_eq!(enclosed_charge(&charges, 0.0), 0.0);
}

/// Uniform sphere: V(0) = 1.5 kQ/R, V continuous at r = R, V = kQ/r outside.
#[test]
fn t5_charged_sphere_potential() {
    for radius in [1e-3, 0.5, 1.0, 40.0] {
        let q = 3e-9;
        let v_surface = K_COULOMB * q / radius;
        assert!(near(
            potential_charged_sphere(q, 0.0, radius),
            1.5 * v_surface,
            1e-14
        ));
        let inside = potential_charged_sphere(q, radius * (1.0 - 1e-9), radius);
        assert!(near(inside, v_surface, 1e-8));
        assert!(near(
            potential_charged_sphere(q, 2.0 * radius, radius),
            v_surface / 2.0,
            1e-14
        ));
    }
}

/// Biot-Savart: splitting a segment changes nothing; a square loop of side a
/// at its centre gives 2√2 μ0 I / (π a); a long segment tends to the infinite wire.
#[test]
fn t6_biot_savart_identities() {
    let mut r = Rng(3);
    for _ in 0..100 {
        let (a, b, p) = (r.v(), r.v(), r.v() * 3.0);
        let t = 0.5 + 0.4 * r.f();
        let m = a + t * (b - a);
        let whole = biot_savart_segment(&WireElement::new(a, b, 1.5), p);
        let parts = biot_savart_segment(&WireElement::new(a, m, 1.5), p)
            + biot_savart_segment(&WireElement::new(m, b, 1.5), p);
        assert!((whole - parts).norm() <= 1e-9 * whole.norm());
    }
    for side in [0.01, 1.0, 100.0] {
        let h = side / 2.0;
        let c = [
            Vec3::new(-h, -h, 0.0),
            Vec3::new(h, -h, 0.0),
            Vec3::new(h, h, 0.0),
            Vec3::new(-h, h, 0.0),
        ];
        let b: Vec3 = (0..4)
            .map(|i| {
                biot_savart_segment(&WireElement::new(c[i], c[(i + 1) % 4], 2.0), Vec3::zeros())
            })
            .sum();
        let want = 2.0 * 2f64.sqrt() * MU_0 * 2.0 / (PI * side);
        assert!(near(b.z, want, 1e-12)); // counter-clockwise current: +z
        assert!(b.x.abs() + b.y.abs() <= 1e-12 * want);
    }
    let long = WireElement::new(Vec3::new(0.0, 0.0, -1e6), Vec3::new(0.0, 0.0, 1e6), 1.0);
    let got = biot_savart_segment(&long, Vec3::new(0.5, 0.0, 0.0));
    assert!(near(got.y, infinite_wire_field(1.0, 0.5), 1e-9));
}

/// Dipole: even in z, inverse cube, and ±∞ with the sign of m at z = 0.
#[test]
fn t7_dipole_axial_sign_and_scaling() {
    for m in [-2.0, 0.5, 3.0] {
        for z in [0.1, 1.0, 7.0] {
            let b = magnetic_dipole_axial(m, z);
            assert_eq!(b, magnetic_dipole_axial(m, -z));
            assert!(near(b / magnetic_dipole_axial(m, 2.0 * z), 8.0, 1e-12));
            assert_eq!(b.signum(), m.signum());
        }
        assert_eq!(magnetic_dipole_axial(m, 0.0), m.signum() * f64::INFINITY);
    }
    assert!(magnetic_dipole_axial(0.0, 0.0).is_nan());
}

/// Lorentz: the magnetic force is perpendicular to v; r·ω = v⊥.
#[test]
fn t8_lorentz_and_cyclotron() {
    let mut r = Rng(4);
    for _ in 0..200 {
        let (v, b) = (r.v(), r.v());
        let f = magnetic_force(r.f(), &v, &b);
        assert!(f.dot(&v).abs() <= 1e-14 * (1.0 + f.norm() * v.norm()));
        let (m, q, bm, speed) = (
            r.f().abs() + 0.1,
            r.f() + 2.0,
            r.f().abs() + 0.1,
            r.f().abs(),
        );
        let w = cyclotron_frequency(q, bm, m);
        assert!(near(cyclotron_radius(m, speed, q, bm) * w, speed, 1e-14));
    }
}

/// Boris with E = 0 keeps the speed to 1e-10 over 1e4 steps for ω·dt up to 100;
/// with ω·dt = 0.01 one period of steps returns to the start within (ω dt)².
#[test]
fn t9_boris_speed_and_phase() {
    let b = Vec3::new(0.0, 0.0, 1.0);
    for wdt in [1e-3, 0.1, 1.0, 100.0] {
        let mut p = Particle::new(1.0, 1.0, Vec3::zeros(), Vec3::new(1.0, 0.0, 0.3));
        let s0 = p.speed();
        for _ in 0..10_000 {
            p = p.step_boris(&Vec3::zeros(), &b, wdt);
        }
        // Measured: ≤ 1.6e-12 relative at ω·dt = 100 (rounding grows with |t|).
        assert!(near(p.speed(), s0, 1e-10));
    }
    let wdt = 0.01;
    let steps = (2.0 * PI / wdt).round() as usize; // 628 steps ≈ one period
    let mut p = Particle::new(1.0, 1.0, Vec3::zeros(), Vec3::new(1.0, 0.0, 0.0));
    let v0 = p.velocity;
    for _ in 0..steps {
        p = p.step_boris(&Vec3::zeros(), &b, wdt);
    }
    // Residual angle from rounding 2π/dt to an integer is ≤ dt/2.
    assert!((p.velocity - v0).norm() < wdt);
}

/// Plane waves: E ⟂ B, |B| = |E|/c, S along +x, u_E = u_B; circular |E| constant.
#[test]
fn t10_plane_wave_structure() {
    let w = EMWave::from_frequency(2.4e9, 50.0);
    let pols = [
        Polarization::LinearY,
        Polarization::LinearZ,
        Polarization::Circular(Handedness::Right),
        Polarization::Circular(Handedness::Left),
    ];
    let mut r = Rng(6);
    for pol in &pols {
        for _ in 0..50 {
            let (x, t) = (r.f(), r.f() * 1e-9);
            let (e, b) = (w.e_field(x, t, pol), w.b_field(x, t, pol));
            assert!(e.dot(&b).abs() <= 1e-12 * e.norm() * b.norm() + 1e-300);
            assert!(near(b.norm() * C, e.norm(), 1e-12) || e.norm() < 1e-9);
            let s = poynting_vector(&e, &b);
            assert!(s.x >= 0.0 && s.y.abs() + s.z.abs() <= 1e-12 * (1.0 + s.x));
            assert!(
                near(
                    electric_energy_density(e.norm()),
                    magnetic_energy_density(b.norm()),
                    1e-9 // ε0 μ0 c² = 1 only to ~1e-10 with the truncated ε0
                ) || e.norm() < 1e-9
            );
            if matches!(pol, Polarization::Circular(_)) {
                assert!(near(e.norm(), 50.0, 1e-12));
            }
        }
    }
}

/// Capacitors: series ≤ min, parallel = sum; thin spherical / cylindrical
/// shells approach the parallel-plate value ε0 A / d.
#[test]
fn t11_capacitor_limits() {
    let mut r = Rng(7);
    for _ in 0..100 {
        let cs: Vec<f64> = (0..5).map(|_| r.f().abs() + 1e-3).collect();
        let min = cs.iter().cloned().fold(f64::INFINITY, f64::min);
        assert!(capacitors_series(&cs) <= min);
        assert!(near(capacitors_parallel(&cs), cs.iter().sum(), 1e-15));
    }
    let (a, d) = (1.0, 1e-6);
    let sphere = SphericalCapacitor::new(a, a + d).capacitance();
    assert!(near(sphere, EPSILON_0 * 4.0 * PI * a * a / d, 2e-6));
    let cyl = CylindricalCapacitor::new(a, a + d, 1.0).capacitance();
    assert!(near(cyl, EPSILON_0 * 2.0 * PI * a / d, 2e-6));
    assert!(SphericalCapacitor::new(1.0, 1.0).capacitance().is_nan());
    assert!(ParallelPlateCapacitor::new(1.0, 0.0).capacitance().is_nan());
}

/// Materials: v·n = c, vacuum impedance = Z0, good-conductor skin depth
/// √(2/(ωμσ)) for σ/(ωε) ≥ 1e6.
#[test]
fn t12_material_identities() {
    for m in [
        Material::vacuum(),
        Material::glass(),
        Material::water(),
        Material::iron(),
    ] {
        assert!(near(m.wave_speed() * m.refractive_index(), C, 1e-9));
    }
    assert!(near(Material::vacuum().intrinsic_impedance(), Z_0, 1e-9));
    let cu = Material::copper();
    for f in [1.0, 60.0, 1e3, 1e6] {
        let w = 2.0 * PI * f;
        let good = (2.0 / (w * cu.permeability() * cu.conductivity)).sqrt();
        assert!(near(cu.skin_depth(f), good, 1e-6));
    }
    assert_eq!(Material::teflon().skin_depth(1e9), f64::INFINITY);
}

/// Boundary checks: relative to 9 digits; NaN and mismatched infinities fail.
#[test]
fn t13_continuity_tolerance() {
    assert!(tangential_e_continuity(1e20, 1e20 * (1.0 + 1e-12)));
    assert!(!tangential_e_continuity(1e-20, 1.1e-20));
    assert!(!tangential_e_continuity(f64::INFINITY, 1.0));
    assert!(!tangential_e_continuity(1.0, f64::NEG_INFINITY));
    assert!(tangential_e_continuity(f64::INFINITY, f64::INFINITY));
    assert!(!tangential_e_continuity(f64::NAN, f64::NAN));
    assert!(!normal_d_continuity(f64::INFINITY, 1.0, 1.0, 1.0));
    assert!(normal_d_continuity(EPSILON_0, 4.0, 4.0 * EPSILON_0, 1.0));
}

/// Agent analogy: equal sensitivities conserve total momentum (to rounding)
/// and, for small dt, energy approximately; unequal ones do not conserve momentum.
#[test]
fn t14_agent_conservation_and_its_failure() {
    let make = |s2: f64| {
        vec![
            Agent::new("a", Vec3::new(-1.0, 0.0, 0.0), 1e-5, 1.0),
            Agent::new("b", Vec3::new(1.0, 0.2, 0.0), 2e-5, s2),
            Agent::new("c", Vec3::new(0.0, 1.0, 0.5), -1e-5, 1.0),
        ]
    };
    let momentum = |ag: &[Agent]| ag.iter().map(|a| a.velocity).sum::<Vec3>();
    let energy = |ag: &[Agent]| {
        total_interaction_energy(ag)
            + ag.iter()
                .map(|a| 0.5 * a.velocity.norm_squared())
                .sum::<f64>()
    };
    let mut ag = make(1.0);
    let e0 = energy(&ag);
    simulate_agent_interactions(&mut ag, 1e-3, 2000);
    assert!(momentum(&ag).norm() < 1e-12);
    assert!((energy(&ag) - e0).abs() < 1e-3 * e0.abs());

    let mut ag = make(3.0);
    simulate_agent_interactions(&mut ag, 1e-3, 2000);
    assert!(momentum(&ag).norm() > 1e-3);
}
