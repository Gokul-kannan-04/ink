//! Node ids are topologically ordered: every node's children have smaller ids.

mod build;
mod differentiate;
mod exact;
mod fingerprint;
mod grid;
mod motion;
mod node;
mod rewrite;
mod scalar;
mod traverse;

#[cfg(test)]
mod tests;

pub use fingerprint::{Fingerprint, mix64};
pub use motion::{DriveRead, MotionRead};
pub use node::{BinOp, Node, NodeId, UnOp, Var};
pub use scalar::{
    atan2_f64, bin_f64, dbin, defined, div_f64, dun, emax_f64, exact_bin, exact_un, ln_f64, lost, pow_f64, un_f64, undefined_bin, undefined_bin_over, undefined_un,
    undefined_un_over, wild,
};

use build::Key;
// These maps index graph-owned keys and traversals sort ids before rebuilding:
// hashing changes neither.
use rustc_hash::{FxHashMap as HashMap, FxHashSet as HashSet};

#[derive(Default)]
pub struct Graph {
    pub nodes: Vec<Node>,
    index: HashMap<Key, NodeId>,
    domains: motion::Domains,
    /// A hash of each node's expression (not its place, nor its names), ordering
    /// commutative operands: one form however the graph was built.
    shapes: Vec<u128>,
    fixed: Vec<bool>,
    /// While `strict`, a number with an operation that has no result keeps its form,
    /// so what reads it can ask (`may_lack_a_result`).
    partial: Vec<bool>,
    /// No fold or identity drops a marker: 0 times it and it less itself keep their
    /// form.
    marked: Vec<bool>,
    markers: HashSet<u32>,
    /// A zero-length segment's 0 / 0 times its length is discarded: a shape's rule,
    /// kept only while strict.
    pub strict: bool,
    constructions: HashMap<NodeId, Node>,
    pub tag_names: Vec<String>,
    pub param_names: Vec<String>,
    pub opaque: Vec<u32>,
    pub grids: Vec<std::sync::Arc<crate::grid::GridData>>,
    pub paths: Vec<Vec<u8>>,
    path_index: HashMap<Vec<u8>, u32>,
    read_forms: HashMap<(u32, u32), NodeId>,
    pub corners: Vec<(NodeId, NodeId)>,
    corner_index: HashMap<(NodeId, NodeId), u32>,
    wild: std::sync::atomic::AtomicU64,
    owned: HashSet<NodeId>,
    /// Kept apart from the same number written, so a fold of one is exact or a band,
    /// never a rounding.
    exact: HashSet<NodeId>,
    /// Each such constant is a node of its own, never shared with the same float
    /// made otherwise.
    reals: HashMap<NodeId, exact::RealConstant>,
}
