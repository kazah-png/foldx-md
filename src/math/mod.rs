//! Numerical primitives: double-precision vector algebra and NeRF internal-coordinate kinematics.

pub mod nerf;
pub mod vec3;

pub use nerf::{place_atom, InternalCoordinate};
pub use vec3::{bond_angle, dihedral_angle, wrap_degrees, Mat3, Vec3};
