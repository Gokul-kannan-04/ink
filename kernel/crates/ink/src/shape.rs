use ink_core::graph::NodeId;
use ink_lang::claims::Held;
use ink_lang::sexp::Sexp;
use ink_lang::view::ModelView;
use ink_lang::{Excluded, InkError, Measured, Package, ReadError, Reader};
use std::sync::Arc;

pub struct Shape;

impl Package for Shape {
    fn name(&self) -> &'static str {
        "shape"
    }

    fn forms(&self) -> &'static [&'static str] {
        &[]
    }

    fn code(&self) -> Option<u128> {
        Some(crate::code())
    }

    fn metrics(&self) -> &'static [(&'static str, &'static str)] {
        &[
            ("min-thickness", "the thinnest wall of a shape (mm), by rays from surface samples: (min-thickness part > t); of (air-around part m), the narrowest gap"),
            ("cavities", "how many enclosed voids a shape has (air no path leads out of) with air deeper than the accuracy, by proof: (cavities part < 1)"),
        ]
    }

    fn metric_quantity(&self, metric: &str) -> Option<ink_lang::units::Quantity> {
        (metric == "min-thickness").then_some(ink_lang::units::Quantity::Length)
    }

    fn shape_metrics(&self) -> &'static [&'static str] {
        &["min-thickness", "cavities"]
    }

    fn exclusions(&self) -> &'static [(&'static str, &'static str)] {
        &[("undecided-cells", "voids a count's finest cells could not rule out")]
    }

    fn shape_accuracy(&self, metric: &str) -> bool {
        metric == "cavities"
    }

    fn plane_metric(&self, _metric: &str) -> bool {
        true
    }

    fn rigid_metric(&self, _metric: &str) -> bool {
        true
    }

    fn shape_metric(&self, v: &mut ModelView, metric: &str, f: NodeId, res: Option<f64>, accuracy: f64) -> Result<Measured, InkError> {
        let measured = |value, at, res| Measured {
            value,
            at,
            res,
            finest: None,
            warnings: Vec::new(),
            excluded: Vec::new(),
            unseen: None,
            unseen_finer: true,
            resolves: 0.0,
            unbounded: None,
            extent: None,
            read_error: None,
            proven: false,
            held: None,
            band: None,
        };
        Ok(match metric {
            "min-thickness" => match v.thickness(f, res) {
                None => measured(Ok(f64::INFINITY), None, None),
                Some(Err((h, why))) => measured(Err(why.into()), None, Some(h)),
                Some(Ok((at, t, h))) => Measured {
                    read_error: Some(ReadError { below: None, above: Some(0.0), proven: true, how: "its rays run through real walls, so a wall they miss only reads thicker" }),
                    ..measured(Ok(t), Some(at), Some(h))
                },
            },
            _ => match v.voids(f, res, accuracy)? {
                None => Measured { proven: true, held: Some(Held::Outright), ..measured(Ok(0.0), None, None) },
                Some(c) => {
                    let held = if c.thin > 0 { Some(Held::SetAside { cells: c.thin, at: c.thin_at }) } else { c.count().map(|_| Held::Outright) };
                    let mut m = Measured { proven: true, held, ..measured(Ok(c.at_least as f64), c.count().is_none().then_some(c.at).flatten(), None) };
                    if let Some((what, decide)) = c.why_undecided() {
                        m.excluded.push(Excluded {
                            possible: false,
                            key: "undecided-cells",
                            value: c.at_most.map_or(f64::INFINITY, |n| n as f64),
                            at: c.at,
                            what,
                            decide,
                            singular: false,
                        });
                    }
                    m
                }
            },
        })
    }

    fn read(&self, r: &mut Reader, form: &Sexp, head: &str, _args: &[Sexp]) -> Result<Arc<dyn ink_lang::Form>, InkError> {
        Err(r.err(form, format!("'{head}' is no form of shape")))
    }
}
