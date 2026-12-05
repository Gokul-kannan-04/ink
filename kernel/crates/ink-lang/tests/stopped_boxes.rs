use ink_lang::motion::item_boxes;
use ink_lang::view::ModelView;
use ink_lang::{Doc, Registry};
use std::path::Path;

static CORE: Registry = Registry::new(&[]);

#[test]
fn stopped_still_item_boxes_returns_no_enclosure_and_retries_cleanly() {
    // SAFETY: single test binary; no ink work has started.
    unsafe { std::env::set_var("INK_NO_CACHE", "1") };
    ink_kernel::stop::at(4e9);

    let src = "(import \"std\")\n(body part (shape (move (box 2 2 2) 2000 0 0)))\n";
    let load = || {
        let mut doc = Doc::load_str_in(&CORE, src, "stopped-boxes", Path::new("."), &[]).unwrap_or_else(|e| panic!("{e:?}"));
        let ctx = doc.ctx(&[], 0.0).unwrap();
        let items = doc.items("part").unwrap();
        (ModelView::new(doc, ctx), items)
    };

    let (mut v, items) = load();
    let f = v.doc.placed_field(&items[0]);
    assert!(v.whole(f));

    let (stopped, own) = ink_kernel::stop::within(0.0, || item_boxes(&mut v, &items));
    assert!(own && !ink_kernel::stop::reached());
    assert_eq!(stopped, vec![(None, false, Vec::new())]);

    let retried = item_boxes(&mut v, &items);
    assert!(retried[0].0.is_some() && retried[0].1, "{retried:?}");

    let (mut fresh, fresh_items) = load();
    assert_eq!(retried, item_boxes(&mut fresh, &fresh_items));
}
