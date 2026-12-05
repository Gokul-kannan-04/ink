//! Tapes derived from tapes, kept while they fit: a query reaches the same few
//! again and again, and building one costs more than evaluating it. Keyed by the
//! source tape's allocation, held weakly so the address is not reused while the
//! entry lives. A clock evicts past `BYTES`. Entries are split among `SHARDS`
//! locks (store lock, then shard, always in that order): one lock for all, on 32
//! threads, spent 15 s of an 8 s wall in the system; 4 s split.

use super::Tape;
use std::collections::{HashMap, VecDeque};
use std::hash::{Hash, Hasher};
use std::sync::{Arc, Mutex, MutexGuard, Weak};

pub const BYTES: usize = 16 << 20;

const SHARDS: usize = 64;

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub(super) enum Ask {
    Narrowed,
    Cone,
}

struct Entry {
    from: Weak<Tape>,
    ask: Ask,
    args: Box<[u8]>,
    content: u64,
    tape: Arc<Tape>,
    reached: bool,
    id: u64,
}

impl Entry {
    fn bytes(&self) -> usize {
        std::mem::size_of::<Entry>() + std::mem::size_of::<Tape>() + self.args.len()
    }
}

struct Held {
    tape: Arc<Tape>,
    entries: usize,
}

type Entries = HashMap<u64, Vec<Entry>>;

fn find<'a>(entries: &'a mut Entries, h: u64, from: &Arc<Tape>, ask: Ask, args: &[u8]) -> Option<&'a mut Entry> {
    entries.get_mut(&h)?.iter_mut().find(|e| e.from.as_ptr() == Arc::as_ptr(from) && e.ask == ask && *e.args == *args)
}

#[derive(Default)]
struct Store {
    tapes: HashMap<u64, Vec<Held>>,
    order: VecDeque<(u64, u64)>,
    bytes: usize,
    next: u64,
}

impl Store {
    fn hold(&mut self, c: u64, tape: Arc<Tape>) -> Arc<Tape> {
        let list = self.tapes.entry(c).or_default();
        if let Some(h) = list.iter_mut().find(|h| h.tape.same(&tape)) {
            h.entries += 1;
            return h.tape.clone();
        }
        self.bytes += tape.bytes();
        list.push(Held { tape: tape.clone(), entries: 1 });
        tape
    }

    fn release(&mut self, c: u64, tape: &Arc<Tape>, gone: &mut Vec<Arc<Tape>>) {
        let Some(list) = self.tapes.get_mut(&c) else { return };
        let Some(at) = list.iter().position(|h| Arc::ptr_eq(&h.tape, tape)) else { return };
        list[at].entries -= 1;
        if list[at].entries == 0 {
            self.bytes -= list[at].tape.bytes();
            gone.push(list.swap_remove(at).tape);
            if list.is_empty() {
                self.tapes.remove(&c);
            }
        }
    }

    fn trim(&mut self, cap: usize, kept: &Kept) -> Vec<Arc<Tape>> {
        let mut gone = Vec::new();
        while self.bytes > cap {
            let Some((h, id)) = self.order.pop_front() else { break };
            let mut entries = kept.shard(h);
            let Some(list) = entries.get_mut(&h) else { continue };
            let Some(at) = list.iter().position(|e| e.id == id) else { continue };
            let e = &mut list[at];
            if e.reached && e.from.strong_count() > 0 {
                e.reached = false;
                self.order.push_back((h, id));
                continue;
            }
            let e = list.swap_remove(at);
            if list.is_empty() {
                entries.remove(&h);
            }
            drop(entries);
            self.bytes -= e.bytes();
            self.release(e.content, &e.tape, &mut gone);
            gone.push(e.tape);
        }
        gone
    }
}

pub(super) struct Kept {
    shards: Box<[Mutex<Entries>]>,
    store: Mutex<Store>,
    cap: usize,
}

impl Kept {
    pub(super) fn new(cap: usize) -> Kept {
        Kept { shards: (0..SHARDS).map(|_| Mutex::default()).collect(), store: Mutex::default(), cap }
    }

    pub(super) fn global() -> &'static Kept {
        static KEPT: std::sync::OnceLock<Kept> = std::sync::OnceLock::new();
        KEPT.get_or_init(|| Kept::new(BYTES))
    }

    fn shard(&self, h: u64) -> MutexGuard<'_, Entries> {
        self.shards[(h >> (64 - SHARDS.trailing_zeros())) as usize].lock().unwrap()
    }

    pub(super) fn get(&self, from: &Arc<Tape>, ask: Ask, args: &[u8], build: impl FnOnce() -> Tape) -> Arc<Tape> {
        let mut hasher = rustc_hash::FxHasher::default();
        (Arc::as_ptr(from) as usize, ask, args).hash(&mut hasher);
        let h = hasher.finish();
        if let Some(e) = find(&mut self.shard(h), h, from, ask, args) {
            e.reached = true;
            return e.tape.clone();
        }
        let tape = Arc::new(build());
        // One an eighth of the cap would drop most of the rest for itself.
        if tape.bytes() + args.len() > self.cap / 8 {
            return tape;
        }
        let c = tape.content();
        let mut s = self.store.lock().unwrap();
        let mut entries = self.shard(h);
        if let Some(e) = find(&mut entries, h, from, ask, args) {
            return e.tape.clone();
        }
        let tape = s.hold(c, tape);
        let id = s.next;
        s.next += 1;
        let e = Entry { from: Arc::downgrade(from), ask, args: args.into(), content: c, tape: tape.clone(), reached: false, id };
        s.bytes += e.bytes();
        entries.entry(h).or_default().push(e);
        drop(entries);
        s.order.push_back((h, id));
        let gone = s.trim(self.cap, self);
        drop(s);
        drop(gone);
        tape
    }

    #[cfg(test)]
    fn bytes(&self) -> usize {
        self.store.lock().unwrap().bytes
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{BinOp, Graph, UnOp, Var};

    fn tape(n: usize) -> Arc<Tape> {
        let mut g = Graph::new();
        let x = g.var(Var::X);
        let mut f = x;
        for k in 1..n {
            let c = g.constant(k as f64);
            let t = g.bin(BinOp::Add, x, c);
            f = g.bin(BinOp::Max, f, t);
        }
        let f = g.un(UnOp::Neg, f);
        Arc::new(Tape::new(&g, f))
    }

    #[test]
    fn kept_tapes_stay_within_the_cap_and_the_reached_stay() {
        let root = tape(64);
        let top = root.len() - 2;
        let one = root.cone(top).bytes() + 512;
        let kept = Kept::new(8 * one);
        let ask = |i: usize| kept.get(&root, Ask::Cone, &(i as u32).to_le_bytes(), || root.cone(i));
        let hot = ask(top);
        for i in 0..top {
            assert!(Arc::ptr_eq(&ask(top), &hot), "the one reached again is kept");
            ask(i);
            assert!(kept.bytes() <= 8 * one, "{} bytes held, at most {}", kept.bytes(), 8 * one);
        }
        let twin = Arc::new((*root).clone());
        let other = kept.get(&twin, Ask::Cone, &(top as u32).to_le_bytes(), || twin.cone(top));
        assert!(Arc::ptr_eq(&other, &hot), "alike from a tape alike: the one kept");
    }

    #[test]
    fn a_tape_too_large_is_not_kept() {
        let (small, large) = (tape(16), tape(4096));
        let one = small.cone(small.len() - 2).bytes() + 512;
        let kept = Kept::new(64 * one);
        let hot: Vec<_> = (0..8).map(|i| kept.get(&small, Ask::Cone, &[i, 0, 0, 0], || small.cone(i as usize))).collect();
        let held = kept.bytes();
        let top = large.len() - 2;
        assert!(large.cone(top).bytes() > 64 * one, "the large one is larger than the cap");
        kept.get(&large, Ask::Cone, &(top as u32).to_le_bytes(), || large.cone(top));
        assert_eq!(kept.bytes(), held, "nothing kept or dropped");
        for (i, t) in hot.iter().enumerate() {
            assert!(Arc::ptr_eq(&kept.get(&small, Ask::Cone, &[i as u8, 0, 0, 0], || small.cone(i)), t));
        }
    }

    #[test]
    fn asked_from_many_threads_each_gets_the_tape_and_the_cap_holds() {
        let root = tape(64);
        let keys = root.len() - 1;
        let built: Vec<Tape> = (0..keys).map(|i| root.cone(i)).collect();
        let one = built.iter().map(|t| t.bytes()).max().unwrap() + 512;
        for (cap, all_fit) in [(4 * keys * one, true), (6 * one, false)] {
            let kept = Kept::new(cap);
            let got: Vec<Vec<Arc<Tape>>> = std::thread::scope(|s| {
                let workers: Vec<_> = (0..8)
                    .map(|w| {
                        let (kept, root) = (&kept, &root);
                        s.spawn(move || {
                            (0..20 * keys).map(|n| (n * 7 + w * 13) % keys).map(|i| (i, kept.get(root, Ask::Cone, &(i as u32).to_le_bytes(), || root.cone(i)))).collect::<Vec<_>>()
                        })
                    })
                    .collect();
                let mut by_key = vec![Vec::new(); keys];
                for w in workers {
                    for (i, t) in w.join().unwrap() {
                        assert!(t.same(&built[i]), "key {i}: the tape that would be built");
                        by_key[i].push(t);
                    }
                }
                by_key
            });
            assert!(kept.bytes() <= cap, "{} bytes held, at most {cap}", kept.bytes());
            if all_fit {
                for (i, ts) in got.iter().enumerate() {
                    assert!(ts.iter().all(|t| Arc::ptr_eq(t, &ts[0])), "key {i}: one tape kept, shared");
                }
            }
        }
    }

    #[test]
    fn nothing_is_held_at_a_cap_of_none() {
        let kept = Kept::new(0);
        let root = tape(16);
        let a = kept.get(&root, Ask::Cone, &[3, 0, 0, 0], || root.cone(3));
        assert_eq!(kept.bytes(), 0);
        let b = kept.get(&root, Ask::Cone, &[3, 0, 0, 0], || root.cone(3));
        assert!(!Arc::ptr_eq(&a, &b) && a.same(&b));
    }
}
