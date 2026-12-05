//! In one rayon pool a thread waiting in a join runs whatever else is queued, so side-by-side searches'
//! first pieces never return; runners take pieces in turn across searches instead.

use std::any::Any;
use std::cell::Cell;
use std::collections::VecDeque;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, OnceLock};

struct Batch {
    run: Box<dyn Fn(usize) + Send + Sync>,
    len: usize,
    begun: AtomicUsize,
    ended: AtomicUsize,
    panic: Mutex<Option<Box<dyn Any + Send>>>,
}

impl Batch {
    fn new(run: Box<dyn Fn(usize) + Send + Sync>, len: usize) -> Arc<Batch> {
        Arc::new(Batch { run, len, begun: AtomicUsize::new(0), ended: AtomicUsize::new(0), panic: Mutex::new(None) })
    }

    /// A later panic's payload is leaked, not dropped, as its drop could panic: this never unwinds.
    fn run(&self, i: usize) {
        if let Err(p) = catch_unwind(AssertUnwindSafe(|| (self.run)(i))) {
            let mut first = self.panic.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
            match first.is_none() {
                true => *first = Some(p),
                false => std::mem::forget(p),
            }
        }
    }

    fn ended(&self) -> bool {
        self.ended.load(Relaxed) == self.len
    }
}

#[derive(Default)]
struct State {
    queue: VecDeque<Arc<Batch>>,
    running: usize,
    wanting: usize,
    idle: usize,
    starting: usize,
}

impl State {
    fn next(&mut self) -> Option<(Arc<Batch>, usize)> {
        let b = self.queue.pop_front()?;
        let i = b.begun.fetch_add(1, Relaxed);
        if i + 1 < b.len {
            self.queue.push_back(b.clone());
        }
        Some((b, i))
    }

    fn next_of(&mut self, b: &Arc<Batch>) -> Option<usize> {
        let i = b.begun.load(Relaxed);
        if i == b.len {
            return None;
        }
        b.begun.store(i + 1, Relaxed);
        if i + 1 == b.len {
            self.queue.retain(|x| !Arc::ptr_eq(x, b));
        }
        Some(i)
    }
}

struct Runners {
    n: usize,
    state: Mutex<State>,
    work: Condvar,
    resume: Condvar,
    done: Condvar,
}

thread_local! {
    static RUNNER: Cell<bool> = const { Cell::new(false) };
}

fn runners() -> &'static Runners {
    static R: OnceLock<Runners> = OnceLock::new();
    R.get_or_init(|| Runners::new(rayon::current_num_threads()))
}

impl Runners {
    fn new(n: usize) -> Runners {
        Runners { n, state: Mutex::default(), work: Condvar::new(), resume: Condvar::new(), done: Condvar::new() }
    }

    fn lock(&self) -> MutexGuard<'_, State> {
        self.state.lock().unwrap()
    }

    fn wake(&'static self, st: &mut State) {
        if st.wanting > 0 && st.running < self.n {
            self.resume.notify_one();
        }
        if st.running + st.wanting < self.n && !st.queue.is_empty() {
            if st.idle > 0 {
                self.work.notify_one();
            } else if st.starting == 0 {
                st.starting += 1;
                // No thread: `each` must not return while a piece may run.
                if let Err(e) = std::thread::Builder::new().name("ink-runner".into()).spawn(move || self.runner()) {
                    eprintln!("ink: no thread for a runner: {e}");
                    std::process::abort();
                }
            }
        }
    }

    fn end(&self, b: &Batch) {
        if b.ended.fetch_add(1, Relaxed) + 1 == b.len {
            self.done.notify_all();
        }
    }

    fn runner(&'static self) {
        RUNNER.set(true);
        let _pool = rayon::ThreadPoolBuilder::new().num_threads(1).use_current_thread().build().expect("a runner's pool");
        let mut st = self.lock();
        st.starting -= 1;
        loop {
            let next = if st.running + st.wanting < self.n { st.next() } else { None };
            match next {
                Some((b, i)) => {
                    st.running += 1;
                    self.wake(&mut st);
                    drop(st);
                    b.run(i);
                    st = self.lock();
                    st.running -= 1;
                    self.end(&b);
                    if st.wanting > 0 {
                        self.resume.notify_one();
                    }
                }
                None => {
                    st.idle += 1;
                    st = self.work.wait(st).unwrap();
                    st.idle -= 1;
                }
            }
        }
    }
}

pub fn here() -> bool {
    RUNNER.get()
}

pub fn count() -> usize {
    runners().n
}

pub fn each<T: Sync, R: Send>(items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    each_on(runners(), items, f)
}

fn each_on<T: Sync, R: Send>(r: &'static Runners, items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    if items.is_empty() {
        return Vec::new();
    }
    let out: Vec<Mutex<Option<R>>> = items.iter().map(|_| Mutex::new(None)).collect();
    let run = |i: usize| {
        let r = f(&items[i]);
        *out[i].lock().unwrap() = Some(r);
    };
    // SAFETY: `run` borrows this frame, which outlives every call: this returns only once each piece has
    // ended (under the lock), and an unwind aborts the process (`Unwinding`) before the frame goes.
    let run = unsafe { std::mem::transmute::<&(dyn Fn(usize) + Sync), &'static (dyn Fn(usize) + Sync)>(&run) };
    let unwinding = Unwinding;
    let b = Batch::new(Box::new(run), items.len());
    let mut st = r.lock();
    st.queue.push_back(b.clone());
    r.wake(&mut st);
    let mut gave = false;
    if RUNNER.get() {
        while let Some(i) = st.next_of(&b) {
            drop(st);
            b.run(i);
            st = r.lock();
            r.end(&b);
        }
        if !b.ended() {
            (st.running, gave) = (st.running - 1, true);
            r.wake(&mut st);
        }
    }
    while !b.ended() {
        st = r.done.wait(st).unwrap();
    }
    std::mem::forget(unwinding);
    if gave {
        st.wanting += 1;
        while st.running >= r.n {
            st = r.resume.wait(st).unwrap();
        }
        (st.wanting, st.running) = (st.wanting - 1, st.running + 1);
    }
    drop(st);
    if let Some(p) = b.panic.lock().unwrap().take() {
        resume_unwind(p);
    }
    out.into_iter().map(|x| x.into_inner().unwrap().expect("each piece ran")).collect()
}

/// Aborts the process if dropped: unwinding out of `each` while its pieces may still run.
struct Unwinding;

impl Drop for Unwinding {
    fn drop(&mut self) {
        std::process::abort();
    }
}

pub fn spawn(job: impl FnOnce() + Send + 'static) {
    let job = Mutex::new(Some(job));
    let b = Batch::new(
        Box::new(move |_| {
            let job = job.lock().unwrap().take();
            job.into_iter().for_each(|j| j());
        }),
        1,
    );
    let r = runners();
    let mut st = r.lock();
    st.queue.push_back(b);
    r.wake(&mut st);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicBool;
    use std::thread::sleep;
    use std::time::Duration;

    thread_local! {
        static IN: Cell<Option<u8>> = const { Cell::new(None) };
    }

    fn piece(s: u8, f: impl FnOnce()) -> bool {
        let outer = IN.replace(Some(s));
        f();
        IN.set(outer);
        outer.is_some_and(|o| o != s)
    }

    fn ms(k: u64) -> Duration {
        Duration::from_millis(k)
    }

    #[test]
    fn a_waiting_piece_runs_only_its_own_work() {
        let n = runners().n;
        let crossed = AtomicBool::new(false);
        std::thread::scope(|s| {
            s.spawn(|| each(&vec![(); n.div_ceil(2)], |_| crossed.fetch_or(piece(0, || _ = rayon::join(|| sleep(ms(20)), || sleep(ms(40)))), Relaxed)));
            for _ in 0..3 {
                s.spawn(|| {
                    for _ in 0..30 {
                        each(&vec![(); 2 * n], |_| crossed.fetch_or(piece(1, || sleep(ms(1))), Relaxed));
                    }
                });
            }
        });
        assert!(!crossed.load(Relaxed), "a piece ran inside another search's");
    }

    #[test]
    fn searches_take_turns() {
        let n = 3;
        let r: &'static Runners = Box::leak(Box::new(Runners::new(n)));
        let (begun, began) = (Mutex::new(Vec::new()), Condvar::new());
        let (turns, turn) = (Mutex::new(0), Condvar::new());
        let piece = |s: u8| {
            begun.lock().unwrap().push(s);
            began.notify_all();
            let mut t = turn.wait_while(turns.lock().unwrap(), |t| *t == 0).unwrap();
            *t -= 1;
        };
        let until = |k: usize| drop(began.wait_while(begun.lock().unwrap(), |b| b.len() < k).unwrap());
        let give = |k: usize| {
            *turns.lock().unwrap() += k;
            turn.notify_all();
        };
        std::thread::scope(|s| {
            s.spawn(|| each_on(r, &vec![(); 4 * n], |_| piece(0)));
            until(n);
            s.spawn(|| each_on(r, &vec![(); n], |_| piece(1)));
            while r.lock().queue.len() < 2 {
                std::thread::yield_now();
            }
            assert_eq!(begun.lock().unwrap().len(), n, "a piece began while every runner was busy");
            for k in n..5 * n {
                give(1);
                until(k + 1);
            }
            give(n);
        });
        let want: Vec<u8> = [vec![0; n], [0, 1].repeat(n), vec![0; 2 * n]].concat();
        assert_eq!(begun.into_inner().unwrap(), want, "the order the searches' pieces began in");
    }
}
