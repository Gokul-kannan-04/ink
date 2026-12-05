/// One JSON line per event appended to `$INK_PROGRESS`: `total`, `running`, `sweep`, `done`, `loaded`,
/// `answer`, `estimates`; each stamped `at` (Unix seconds).
pub fn progress(mut line: serde_json::Value) {
    use std::io::Write;
    if let Some(f) = sink()
        && let Ok(mut f) = f.lock()
    {
        if let (Some(o), Ok(now)) = (line.as_object_mut(), std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH)) {
            o.insert("at".into(), serde_json::json!(now.as_secs_f64()));
        }
        // One write, so a reader (or a kill) never meets half a line.
        let _ = f.write_all(format!("{line}\n").as_bytes());
    }
}

type Sink = Option<std::sync::Mutex<std::fs::File>>;

fn sink() -> &'static Sink {
    static SINK: std::sync::OnceLock<Sink> = std::sync::OnceLock::new();
    SINK.get_or_init(|| {
        let path = std::env::var_os("INK_PROGRESS")?;
        std::fs::OpenOptions::new().create(true).append(true).open(path).ok().map(std::sync::Mutex::new)
    })
}

pub fn reporting() -> bool {
    sink().is_some()
}
