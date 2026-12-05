pub mod cache;
pub mod centred;
pub mod feature;
pub mod integral;
pub mod mesh;
pub mod motion;
pub mod octree;
pub mod once;
pub mod progress;
pub mod query;
pub mod ranged;
pub mod rigid;
pub mod runners;
pub mod scope;
pub mod search;
pub mod stop;
#[cfg(test)]
mod test_fields;
pub mod voids;

// Last, so the compiler reads what `code()` hashes after the rest of the crate.
include!(concat!(env!("OUT_DIR"), "/code.rs"));
