//! Written with core ops as in the .ink file quoted with each, so the CLI and the test evaluate the same graph.

use ink_core::V3;
use ink_core::eval::Ctx;
use ink_core::graph::{BinOp, Graph, NodeId, UnOp, Var};
use ink_core::tape::Tape;
use std::sync::Arc;

pub const LO: V3 = [-50.0; 3];
pub const HI: V3 = [50.0; 3];

pub fn at(t: f64) -> Ctx {
    Ctx::new(t, vec![])
}

pub struct B(pub Graph);

impl B {
    pub fn new() -> B {
        B(Graph::new())
    }
    pub fn c(&mut self, v: f64) -> NodeId {
        self.0.constant(v)
    }
    pub fn v(&mut self, v: Var) -> NodeId {
        self.0.var(v)
    }
    pub fn un(&mut self, op: UnOp, a: NodeId) -> NodeId {
        self.0.un(op, a)
    }
    pub fn bin(&mut self, op: BinOp, a: NodeId, b: NodeId) -> NodeId {
        self.0.bin(op, a, b)
    }
    pub fn slab(&mut self, a: NodeId, c: f64, h: f64) -> NodeId {
        let c = self.c(c);
        let d = self.bin(BinOp::Sub, a, c);
        let d = self.un(UnOp::Abs, d);
        let h = self.c(h);
        self.bin(BinOp::Sub, d, h)
    }
    pub fn max3(&mut self, a: NodeId, b: NodeId, c: NodeId) -> NodeId {
        let ab = self.bin(BinOp::Max, a, b);
        self.bin(BinOp::Max, ab, c)
    }
    pub fn clip(&mut self, f: NodeId) -> Arc<Tape> {
        let mut p = Vec::new();
        for v in [Var::X, Var::Y, Var::Z] {
            let (x, l, h) = (self.v(v), self.c(LO[0]), self.c(HI[0]));
            p.push(self.bin(BinOp::Sub, l, x));
            p.push(self.bin(BinOp::Sub, x, h));
        }
        let a = self.bin(BinOp::Max, p[1], p[2]);
        let a = self.bin(BinOp::Max, p[0], a);
        let b = self.bin(BinOp::Max, p[4], p[5]);
        let b = self.bin(BinOp::Max, p[3], b);
        let bx = self.bin(BinOp::Max, a, b);
        let f = self.bin(BinOp::Max, f, bx);
        Arc::new(Tape::new(&self.0, f))
    }
    pub fn tape(&self, f: NodeId) -> Tape {
        Tape::new(&self.0, f)
    }

    pub fn cuboid(&mut self, c: V3, h: V3) -> NodeId {
        let (x, y, z) = (self.v(Var::X), self.v(Var::Y), self.v(Var::Z));
        let (a, b, d) = (self.slab(x, c[0], h[0]), self.slab(y, c[1], h[1]), self.slab(z, c[2], h[2]));
        self.max3(a, b, d)
    }
    pub fn ball(&mut self, r: f64) -> NodeId {
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| self.v(v));
        let [xx, yy, zz] = [x, y, z].map(|a| self.un(UnOp::Square, a));
        let rr = self.bin(BinOp::Add, xx, yy);
        let r2 = self.bin(BinOp::Add, rr, zz);
        let len = self.un(UnOp::Sqrt, r2);
        let rc = self.c(r);
        self.bin(BinOp::Sub, len, rc)
    }
    pub fn cylinder_z(&mut self, r: f64, h: f64, z0: f64) -> NodeId {
        let [x, y, z] = [Var::X, Var::Y, Var::Z].map(|v| self.v(v));
        let (xx, yy) = (self.un(UnOp::Square, x), self.un(UnOp::Square, y));
        let rr = self.bin(BinOp::Add, xx, yy);
        let rho = self.un(UnOp::Sqrt, rr);
        let rc = self.c(r);
        let side = self.bin(BinOp::Sub, rho, rc);
        let ends = self.slab(z, z0, 0.5 * h);
        self.bin(BinOp::Max, side, ends)
    }
    pub fn thread_iso(&mut self, at: [NodeId; 3], d: f64, p: f64) -> NodeId {
        let (xx, yy) = (self.un(UnOp::Square, at[0]), self.un(UnOp::Square, at[1]));
        let rr = self.bin(BinOp::Add, xx, yy);
        let r = self.un(UnOp::Sqrt, rr);
        let (major, minor) = (self.c(0.5 * d), self.c(0.5 * d - 0.5412659 * p));
        let a = self.bin(BinOp::Atan2, at[1], at[0]);
        let deg = self.un(UnOp::Deg, a);
        let c360 = self.c(360.0);
        let turns = self.bin(BinOp::Div, deg, c360);
        let pc = self.c(p);
        let along = self.bin(BinOp::Div, at[2], pc);
        let q = self.bin(BinOp::Sub, turns, along);
        let fl = self.un(UnOp::Floor, q);
        let fr = self.bin(BinOp::Sub, q, fl);
        let half = self.c(0.5);
        let off = self.bin(BinOp::Sub, fr, half);
        let off = self.un(UnOp::Abs, off);
        let crest = self.bin(BinOp::Mul, pc, off);
        let nr = self.un(UnOp::Neg, r);
        let zero = self.c(0.0);
        let w = self.0.select(nr, crest, zero);
        let (to_minor, to_major) = (self.bin(BinOp::Sub, r, minor), self.bin(BinOp::Sub, r, major));
        let flank = {
            let h = self.bin(BinOp::Mul, half, to_minor);
            let k = self.c(0.375 * p);
            let wk = self.bin(BinOp::Sub, w, k);
            let s = self.c(0.8660254);
            let sw = self.bin(BinOp::Mul, s, wk);
            self.bin(BinOp::Add, h, sw)
        };
        let outer = self.bin(BinOp::Max, to_major, flank);
        let f = self.bin(BinOp::Min, outer, to_minor);
        let flank_r = 0.5 * d - 0.5412659 * p - 0.65 * p;
        let k = self.c((1.0 + 0.75 * (p / (2.0 * std::f64::consts::PI * flank_r)).powi(2)).sqrt());
        self.0.lipschitz(f, k)
    }
}

/// CPU seconds from /proc as the process exits (USER_HZ is 100 a second on Linux).
#[cfg(target_os = "linux")]
pub fn alone(name: &str, flag: &str) -> (bool, f64) {
    use std::process::{Command, Stdio};
    let mut c = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", name, "--test-threads", "1"])
        .env(flag, "1")
        .env("RAYON_NUM_THREADS", "4")
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    let mut out = c.stdout.take().unwrap();
    let read = std::thread::spawn(move || {
        let mut s = String::new();
        _ = std::io::Read::read_to_string(&mut out, &mut s);
        s
    });
    let stat = || {
        let s = std::fs::read_to_string(format!("/proc/{}/stat", c.id())).ok()?;
        let f: Vec<&str> = s.rsplit_once(')')?.1.split_whitespace().collect();
        Some((f[0] == "Z", (f[11].parse::<f64>().ok()? + f[12].parse::<f64>().ok()?) / 100.0))
    };
    let cpu = loop {
        match stat() {
            Some((true, cpu)) => break cpu,
            Some(_) => std::thread::sleep(std::time::Duration::from_millis(10)),
            None => panic!("{name}: its process was reaped unread"),
        }
    };
    let ok = c.wait().unwrap().success();
    (ok && read.join().unwrap().contains("test result: ok. 1 passed"), cpu)
}

#[cfg(not(target_os = "linux"))]
pub fn alone(name: &str, flag: &str) -> (bool, f64) {
    let out = std::process::Command::new(std::env::current_exe().unwrap()).args(["--exact", name, "--test-threads", "1"]).env(flag, "1").output().unwrap();
    (out.status.success() && String::from_utf8_lossy(&out.stdout).contains("test result: ok. 1 passed"), 0.0)
}
