use crate::model::Model;

pub struct Stepped {
    pub end: f64,
    pub steps: usize,
    pub rejected: usize,
    pub evaluations: usize,
    pub stopped: Option<(f64, String)>,
}

pub struct Springs {
    pub joints: Vec<Following>,
    pub held: Vec<String>,
    pub spans: Vec<Span>,
    pub still: Option<f64>,
}

pub struct Following {
    pub path: String,
    pub turn: bool,
    pub peak: f64,
    pub at: f64,
    pub end: f64,
    pub ringing: Option<Ringing>,
    pub effort: Option<f64>,
}

pub struct Ringing {
    pub from: f64,
    pub amplitude: f64,
    pub frequency: Option<f64>,
    pub share: Option<f64>,
}

pub struct Span {
    pub name: String,
    pub site: String,
    pub least: (f64, f64),
    pub most: (f64, f64),
}

pub enum Fail {
    Refused(String),
    Unbalanced { locked: bool, why: String },
}

pub struct Layout {
    pub ns: usize,
    pub w: Vec<usize>,
    pub y: Vec<usize>,
    pub nr: usize,
    pub gyration: Vec<f64>,
    pub own: Vec<f64>,
}

impl Layout {
    pub(super) fn n(&self) -> usize {
        self.ns + self.w.len()
    }

    pub(super) fn of(model: &Model) -> Layout {
        let (ns, nr) = (model.simulated.len(), model.released().len());
        Layout { ns, w: (0..nr).collect(), y: Vec::new(), nr, gyration: vec![1.0; ns + nr], own: vec![1.0; ns + nr] }
    }
}
