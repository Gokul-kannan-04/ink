pub mod distance;
pub mod eval;
pub mod exact;
pub mod graph;
pub mod grid;
pub mod interval;
pub mod period;
pub mod screw;
pub mod sign;
pub mod symmetry;
pub mod tape;
pub mod v3;

pub type V3 = [f64; 3];

// Last, so the compiler reads what it hashes after the rest of the crate.
include!(concat!(env!("OUT_DIR"), "/code.rs"));
