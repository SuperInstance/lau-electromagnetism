pub mod vector;
pub mod constants;
pub mod electrostatics;
pub mod magnetostatics;
pub mod maxwell;
pub mod waves;
pub mod potential;
pub mod capacitance;
pub mod lorentz;
pub mod materials;
pub mod agent_field;

pub use vector::Vec3;
pub use constants::*;

#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
