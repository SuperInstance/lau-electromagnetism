use crate::constants::{EPSILON_0, MU_0};

/// Material electromagnetic properties.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct Material {
    pub name: String,
    pub relative_permittivity: f64,
    pub relative_permeability: f64,
    pub conductivity: f64,
}

impl Material {
    pub fn new(name: &str, epsilon_r: f64, mu_r: f64, sigma: f64) -> Self {
        Self {
            name: name.to_string(),
            relative_permittivity: epsilon_r,
            relative_permeability: mu_r,
            conductivity: sigma,
        }
    }

    pub fn permittivity(&self) -> f64 {
        self.relative_permittivity * EPSILON_0
    }
    pub fn permeability(&self) -> f64 {
        self.relative_permeability * MU_0
    }
    pub fn wave_speed(&self) -> f64 {
        1.0 / (self.permittivity() * self.permeability()).sqrt()
    }
    pub fn refractive_index(&self) -> f64 {
        (self.relative_permittivity * self.relative_permeability).sqrt()
    }
    pub fn intrinsic_impedance(&self) -> f64 {
        (self.permeability() / self.permittivity()).sqrt()
    }
    pub fn wavelength_in_material(&self, lambda0: f64) -> f64 {
        lambda0 / self.refractive_index()
    }

    /// Depth (m) at which a plane wave of `frequency` (Hz) falls by 1/e, valid
    /// for any conductivity (S/m).
    pub fn skin_depth(&self, frequency: f64) -> f64 {
        if self.conductivity == 0.0 || frequency == 0.0 {
            return f64::INFINITY;
        }
        let omega = 2.0 * std::f64::consts::PI * frequency;
        let x = self.conductivity / (omega * self.permittivity());
        // attenuation = omega sqrt(mu eps / 2) sqrt(sqrt(1 + x^2) - 1)
        let root = x / (x.hypot(1.0) + 1.0).sqrt();
        1.0 / (omega * (self.permeability() * self.permittivity() / 2.0).sqrt() * root)
    }

    pub fn is_dielectric(&self) -> bool {
        self.conductivity < 1e-10
    }
    pub fn is_conductor(&self) -> bool {
        self.conductivity > 1e3
    }

    pub fn vacuum() -> Self {
        Self::new("vacuum", 1.0, 1.0, 0.0)
    }
    pub fn air() -> Self {
        Self::new("air", 1.0006, 1.0000004, 0.0)
    }
    pub fn glass() -> Self {
        Self::new("glass", 4.5, 1.0, 1e-12)
    }
    pub fn water() -> Self {
        Self::new("water", 80.0, 1.0, 5.5e-6)
    }
    pub fn copper() -> Self {
        Self::new("copper", 1.0, 0.999994, 5.96e7)
    }
    pub fn iron() -> Self {
        Self::new("iron", 1.0, 5000.0, 1.0e7)
    }
    pub fn teflon() -> Self {
        Self::new("teflon", 2.1, 1.0, 0.0)
    }
}

/// Electric displacement field: D = εE
pub fn displacement_field(epsilon: f64, e: f64) -> f64 {
    epsilon * e
}

/// Magnetization: M = (μᵣ - 1)H
pub fn magnetization(mu_r: f64, h: f64) -> f64 {
    (mu_r - 1.0) * h
}

/// B from H: B = μ₀μᵣH
pub fn b_from_h(mu_r: f64, h: f64) -> f64 {
    MU_0 * mu_r * h
}

/// Polarization: P = ε₀(εᵣ - 1)E
pub fn polarization(epsilon_r: f64, e: f64) -> f64 {
    EPSILON_0 * (epsilon_r - 1.0) * e
}

/// Tangential E continuity: E₁ₜ = E₂ₜ (relative tolerance 1e-9).
pub fn tangential_e_continuity(e1_t: f64, e2_t: f64) -> bool {
    equal_within_rounding(e1_t, e2_t)
}

/// Equal to 9 digits, whatever the size of the values. NaN is never equal;
/// an infinity equals only the same infinity.
fn equal_within_rounding(a: f64, b: f64) -> bool {
    a == b || ((a - b).abs() <= 1e-9 * a.abs().max(b.abs()) && a.is_finite() && b.is_finite())
}

/// Normal D continuity: ε₁E₁ₙ = ε₂E₂ₙ (relative tolerance 1e-9).
/// Holds only without free surface charge.
pub fn normal_d_continuity(eps1: f64, e1_n: f64, eps2: f64, e2_n: f64) -> bool {
    equal_within_rounding(eps1 * e1_n, eps2 * e2_n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants::C;

    #[test]
    fn test_vacuum_properties() {
        let v = Material::vacuum();
        assert!((v.permittivity() - EPSILON_0).abs() < 1e-20);
        assert!((v.permeability() - MU_0).abs() < 1e-20);
        assert!((v.wave_speed() - C).abs() / C < 1e-6);
        assert!((v.refractive_index() - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_glass_refractive_index() {
        let g = Material::glass();
        assert!((g.refractive_index() - 4.5_f64.sqrt()).abs() < 1e-10);
    }

    #[test]
    fn test_water_high_permittivity() {
        assert!((Material::water().relative_permittivity - 80.0).abs() < 0.1);
    }

    #[test]
    fn test_copper_skin_depth() {
        let delta = Material::copper().skin_depth(1e6);
        assert!(delta > 0.0 && delta < 0.001);
    }

    #[test]
    fn test_iron_high_permeability() {
        assert!(Material::iron().relative_permeability > 1000.0);
    }

    #[test]
    fn test_teflon_low_loss() {
        let t = Material::teflon();
        assert!(t.is_dielectric());
        assert!(!t.is_conductor());
    }

    #[test]
    fn test_intrinsic_impedance_vacuum() {
        let eta = Material::vacuum().intrinsic_impedance();
        assert!((eta - 376.73).abs() < 0.1);
    }

    #[test]
    fn test_wavelength_in_glass() {
        let g = Material::glass();
        let lambda0 = 500e-9;
        assert!((g.wavelength_in_material(lambda0) - lambda0 / g.refractive_index()).abs() < 1e-20);
    }

    #[test]
    fn test_displacement_field() {
        assert!((displacement_field(EPSILON_0, 100.0) - EPSILON_0 * 100.0).abs() < 1e-15);
    }

    #[test]
    fn test_polarization() {
        let expected = EPSILON_0 * 3.0 * 100.0;
        assert!((polarization(4.0, 100.0) - expected).abs() < 1e-15);
    }
}
