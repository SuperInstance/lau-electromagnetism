use lau_electromagnetism::capacitance::capacitors_series;
use lau_electromagnetism::electrostatics::{coulomb_force, PointCharge};
use lau_electromagnetism::lorentz::{
    cyclotron_frequency, cyclotron_radius, HelicalMotion, Particle,
};
use lau_electromagnetism::magnetostatics::{
    biot_savart_segment, magnetic_dipole_axial, WireElement,
};
use lau_electromagnetism::materials::{normal_d_continuity, Material};
use lau_electromagnetism::potential::scalar_potential_point_charge;
use lau_electromagnetism::{Vec3, EPSILON_0, MU_0};

/// Small fixed-seed generator: uniform in [-1, 1).
struct Rng(u64);
impl Rng {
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
fn electron_cyclotron_is_finite() {
    let (e, m) = (1.602176634e-19, 9.1093837015e-31);
    assert!(near(cyclotron_radius(m, 1e6, -e, 1.0), 5.685630e-6, 1e-6));
    assert!(near(cyclotron_frequency(-e, 1.0, m), 1.758820e11, 1e-6));
    let p = Particle::new(1.0, 1.0, Vec3::zeros(), Vec3::zeros());
    let h = HelicalMotion::compute(&p, 1.0, 1.0, 1.0);
    assert!(near(h.pitch, 2.0 * std::f64::consts::PI, 1e-12));
}

/// The exact segment field against a fine midpoint sum.
#[test]
fn biot_savart_matches_quadrature() {
    let mut r = Rng(5);
    let mut tested = 0;
    while tested < 30 {
        let (a, b, p) = (r.v(), r.v(), r.v());
        let n = (b - a).normalize();
        if ((p - a) - (p - a).dot(&n) * n).norm() < 0.2 {
            continue;
        }
        tested += 1;
        let steps = 20_000;
        let dl = (b - a) / steps as f64;
        let mut sum = Vec3::zeros();
        for i in 0..steps {
            let d = p - (a + dl * (i as f64 + 0.5));
            sum += MU_0 / (4.0 * std::f64::consts::PI) * 2.0 * dl.cross(&d) / d.norm().powi(3);
        }
        let got = biot_savart_segment(&WireElement::new(a, b, 2.0), p);
        assert!((got - sum).norm() <= 1e-6 * sum.norm());
    }
    // Close to a short wire the field tends to the infinite-wire value.
    let wire = WireElement::new(Vec3::new(0.0, 0.0, -1.0), Vec3::new(0.0, 0.0, 1.0), 1.0);
    let got = biot_savart_segment(&wire, Vec3::new(1e-4, 0.0, 0.0));
    assert!(near(
        got.y,
        MU_0 / (2.0 * std::f64::consts::PI * 1e-4),
        1e-6
    ));
}

#[test]
fn signs_tolerances_and_undefined_points() {
    assert!(magnetic_dipole_axial(1.0, -1.0) > 0.0);
    assert_eq!(scalar_potential_point_charge(2.0, 0.0), f64::INFINITY);
    assert!(!normal_d_continuity(EPSILON_0, 1.0, 4.0 * EPSILON_0, 1.0));
    assert!(capacitors_series(&[]).is_nan());
    let q = PointCharge::new(Vec3::zeros(), 1.0);
    assert!(coulomb_force(&q, &q).x.is_nan());
    // Good conductor: sqrt(2 / (w mu sigma)). Copper at 50 Hz is about 9.2 mm.
    assert!(near(Material::copper().skin_depth(50.0), 9.22e-3, 1e-2));
    // Poor conductor at high frequency: (2 / sigma) sqrt(eps / mu).
    let w = Material::new("w", 80.0, 1.0, 1e-3);
    let want = 2.0 / 1e-3 * (w.permittivity() / w.permeability()).sqrt();
    assert!(near(w.skin_depth(1e12), want, 1e-6));
}
