use crate::constants::MU_0;
use crate::vector::Vec3;

/// A current-carrying wire element for Biot-Savart computation.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct WireElement {
    pub start: Vec3,
    pub end: Vec3,
    pub current: f64,
}

impl WireElement {
    pub fn new(start: Vec3, end: Vec3, current: f64) -> Self {
        Self {
            start,
            end,
            current,
        }
    }

    pub fn direction(&self) -> Vec3 {
        let d = self.end - self.start;
        if d.norm() < f64::EPSILON {
            Vec3::zeros()
        } else {
            d.normalize()
        }
    }

    pub fn length(&self) -> f64 {
        (self.end - self.start).norm()
    }

    pub fn midpoint(&self) -> Vec3 {
        (self.start + self.end) / 2.0
    }
}

/// Field (tesla) of a straight segment carrying a steady current, from the
/// exact integral of the Biot-Savart law. NaN at a point on the segment.
pub fn biot_savart_segment(wire: &WireElement, point: Vec3) -> Vec3 {
    let dl = wire.end - wire.start;
    let length = dl.norm();
    if length == 0.0 {
        return Vec3::zeros();
    }
    let n = dl / length;
    let from_start = point - wire.start;
    let along = from_start.dot(&n);
    let perp = from_start - along * n;
    let d2 = perp.norm_squared();
    let beyond = along - length;
    if d2 == 0.0 {
        return if along >= 0.0 && beyond <= 0.0 {
            Vec3::from_element(f64::NAN)
        } else {
            Vec3::zeros()
        };
    }
    let (r1, r2) = (along.hypot(d2.sqrt()), beyond.hypot(d2.sqrt()));
    let (c1, c2) = (along / r1, beyond / r2);
    // (c1 - c2) / d^2, rewritten where the two nearly cancel.
    let factor = if c1 * c2 > 0.0 {
        (1.0 / (r2 * r2) - 1.0 / (r1 * r1)) / (c1 + c2)
    } else {
        (c1 - c2) / d2
    };
    (MU_0 / (4.0 * std::f64::consts::PI)) * wire.current * factor * n.cross(&perp)
}

/// Magnetic field from an infinite straight wire at perpendicular distance d.
/// B = μ₀ I / (2π d)
pub fn infinite_wire_field(current: f64, distance: f64) -> f64 {
    MU_0 * current / (2.0 * std::f64::consts::PI * distance)
}

/// Magnetic field at center of a circular current loop.
/// B = μ₀ I / (2R)
pub fn loop_center_field(current: f64, radius: f64) -> f64 {
    MU_0 * current / (2.0 * radius)
}

/// Ampere's law: ∮ B·dl = μ₀ I_enc
pub fn amperes_law_circular(current: f64, _radius: f64) -> f64 {
    MU_0 * current
}

/// Axial field component (tesla, along the moment) of a point magnetic dipole
/// on its axis: B = (μ₀/4π) 2m/|z|³. Same sign on both sides; at z = 0 it is
/// ±∞ with the sign of `moment` (NaN for a zero moment).
pub fn magnetic_dipole_axial(moment: f64, z: f64) -> f64 {
    if z == 0.0 {
        return moment * f64::INFINITY;
    }
    (MU_0 / (4.0 * std::f64::consts::PI)) * 2.0 * moment / (z * z * z).abs()
}

/// Solenoid field: B = μ₀ n I
pub fn solenoid_field(turns_per_meter: f64, current: f64) -> f64 {
    MU_0 * turns_per_meter * current
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::vector;

    #[test]
    fn test_infinite_wire_field() {
        let b = infinite_wire_field(1.0, 1.0);
        let expected = MU_0 / (2.0 * std::f64::consts::PI);
        assert!((b - expected).abs() / expected < 1e-10);
    }

    #[test]
    fn test_infinite_wire_inverse_distance() {
        let b1 = infinite_wire_field(1.0, 1.0);
        let b2 = infinite_wire_field(1.0, 2.0);
        assert!((b1 / b2 - 2.0).abs() < 1e-10);
    }

    #[test]
    fn test_loop_center_field() {
        let b = loop_center_field(1.0, 0.1);
        let expected = MU_0 * 1.0 / (2.0 * 0.1);
        assert!((b - expected).abs() / expected < 1e-10);
    }

    #[test]
    fn test_amperes_law() {
        let circulation = amperes_law_circular(5.0, 0.5);
        let expected = MU_0 * 5.0;
        assert!((circulation - expected).abs() / expected < 1e-10);
    }

    #[test]
    fn test_solenoid_field() {
        let b = solenoid_field(1000.0, 1.0);
        let expected = MU_0 * 1000.0;
        assert!((b - expected).abs() / expected < 1e-10);
    }

    #[test]
    fn test_biot_savart_straight_wire() {
        let wire = WireElement::new(vector![0.0, 0.0, -1.0], vector![0.0, 0.0, 1.0], 1.0);
        let point = vector![1.0, 0.0, 0.0];
        let b = biot_savart_segment(&wire, point);
        assert!(b.norm() > 0.0);
    }

    #[test]
    fn test_magnetic_dipole_cube_law() {
        let b1 = magnetic_dipole_axial(1.0, 1.0);
        let b2 = magnetic_dipole_axial(1.0, 2.0);
        assert!((b1 / b2 - 8.0).abs() < 1e-6);
    }
}
