#[derive(Clone, Debug)]
pub struct InkError {
    pub message: String,
    pub file: String,
    pub line: u32,
    pub col: u32,
    pub hint: Option<String>,
    pub called_from: Vec<(String, String, u32, u32)>,
    pub open: Option<Open>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Open {
    Lacks,
    Outside,
    Stopped,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Refused {
    pub why: String,
    pub open: Option<Open>,
}

impl Refused {
    pub fn lacks(why: impl Into<String>) -> Refused {
        Refused { why: why.into(), open: Some(Open::Lacks) }
    }
    pub fn time_limit(what: impl std::fmt::Display) -> Refused {
        let e = InkError::time_limit(what);
        Refused { why: e.message, open: e.open }
    }

    pub fn outside(why: impl Into<String>) -> Refused {
        Refused { why: why.into(), open: Some(Open::Outside) }
    }
}

impl From<String> for Refused {
    fn from(why: String) -> Refused {
        Refused { why, open: None }
    }
}

impl From<&str> for Refused {
    fn from(why: &str) -> Refused {
        Refused { why: why.into(), open: None }
    }
}

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(&self.why)
    }
}

impl InkError {
    pub fn msg(m: impl Into<String>) -> InkError {
        InkError { message: m.into(), file: String::new(), line: 0, col: 0, hint: None, called_from: Vec::new(), open: None }
    }

    pub fn time_limit(what: impl std::fmt::Display) -> InkError {
        InkError { open: Some(Open::Stopped), ..Self::msg(format!("{what} was stopped by the time limit")) }
    }

    pub fn bounds_stopped(target: &str) -> InkError {
        Self::time_limit(format!("the bounds search for {target}"))
    }

    pub fn to_json(&self) -> serde_json::Value {
        let mut v = serde_json::json!({ "message": self.message });
        if self.line > 0 {
            v["at"] = serde_json::json!({ "file": self.file, "line": self.line, "col": self.col });
        }
        if let Some(h) = &self.hint {
            v["hint"] = serde_json::json!(h);
        }
        if !self.called_from.is_empty() {
            let mut frames: Vec<(serde_json::Value, usize)> = Vec::new();
            for (f, file, line, col) in &self.called_from {
                let j = serde_json::json!({"fn": f, "file": file, "line": line, "col": col});
                match frames.last_mut() {
                    Some((last, n)) if *last == j => *n += 1,
                    _ => frames.push((j, 1)),
                }
            }
            v["called_from"] = frames
                .into_iter()
                .map(|(mut j, n)| {
                    if n > 1 {
                        j["times"] = serde_json::json!(n);
                    }
                    j
                })
                .collect();
        }
        v
    }
}

impl From<String> for InkError {
    fn from(m: String) -> Self {
        InkError::msg(m)
    }
}

impl From<Refused> for String {
    fn from(refused: Refused) -> String {
        refused.why
    }
}
