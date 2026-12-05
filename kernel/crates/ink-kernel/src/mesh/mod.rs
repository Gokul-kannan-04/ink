//! Sparse manifold dual contouring: one QEF vertex per patch (not per cell) keeps thin walls manifold;
//! ambiguous faces are resolved by the field at the face centre, which both neighbours compute identically.

mod analysis;
mod brick;
mod build;
mod contour;
mod flat;
pub mod printability;
mod proof;
mod report;
mod search;
mod solid;

#[cfg(test)]
mod tests;

pub use analysis::{Analysis, Mesh, Shell, analyze, find};
pub use build::{mesh, mesh_checked, mesh_in_time, mesh_whole};
pub use flat::Even;
pub use report::{BRICK_TRIANGLES, Limit, MAX_REGIONS, Region, Unresolved};
pub use solid::crossing;
