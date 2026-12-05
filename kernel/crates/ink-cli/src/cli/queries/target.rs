use crate::{InkError, Item, Session};
use ink::view::Local;

pub(super) const EMPTY_CAUSE: &str = "(max a b) is the intersection of a and b, (min a b) their union. Shapes that only touch don't intersect";

pub(super) fn bounded_local(s: &mut Session, it: &Item) -> Result<Option<Local>, InkError> {
    let local = s.local(it);
    if local.is_none() {
        let f = s.doc.placed_field(it);
        s.reach(f).require_whole(&it.label)?;
    }
    Ok(local)
}

pub(super) fn whole_placed_field(s: &mut Session, it: &Item) -> Result<u32, InkError> {
    let f = s.doc.placed_field(it);
    let reach = s.reach(f);
    reach.check_stopped(&it.label)?;
    if !reach.whole {
        if let Some(local) = s.local(it) {
            let Some((lo, hi, _)) = s.bounds_checked(local.shape).map_err(|_| InkError::bounds_stopped(&it.label))? else {
                return Ok(s.doc.g.constant(1.0));
            };
            let (lo, hi) = local.world_box(lo, hi);
            let (lo, hi) = (lo.map(f64::next_down), hi.map(f64::next_up));
            if lo.into_iter().chain(hi).all(f64::is_finite) {
                let enclosed = s.doc.clip(f, lo, hi);
                s.reach(enclosed).require_whole(&it.label)?;
                return Ok(enclosed);
            }
        }
        reach.require_whole(&it.label)?;
    }
    Ok(f)
}
