pub mod agent_field;
pub mod capacitance;
pub mod constants;
pub mod electrostatics;
pub mod lorentz;
pub mod magnetostatics;
pub mod materials;
pub mod maxwell;
pub mod potential;
pub mod vector;
pub mod waves;

pub use constants::*;
pub use vector::Vec3;

#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
