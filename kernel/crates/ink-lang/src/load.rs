use super::*;

fn top_names(forms: &[Sexp], registry: &Registry) -> HashSet<String> {
    const DEFINING: &[&str] = &["def", "fn", "param", "members", "body", "assembly", "require"];
    let mut all = HashSet::new();
    for f in forms {
        let Some([h, n, ..]) = f.list() else { continue };
        let n = match n.list() {
            Some([n, ..]) if matches!(h.sym(), Some("assembly" | "body")) => n,
            _ => n,
        };
        let (Some(h), Some(n)) = (h.sym(), n.sym()) else { continue };
        if DEFINING.contains(&h) || registry.package(h).is_some() {
            all.insert(n.to_string());
        }
    }
    all
}

thread_local! {
    static GIVEN: std::cell::RefCell<Vec<std::path::PathBuf>> = const { std::cell::RefCell::new(Vec::new()) };
}

pub fn import_dirs() -> Vec<std::path::PathBuf> {
    let dirs = std::env::var_os("INK_PATH").unwrap_or_default();
    let ink_path = std::env::split_paths(&dirs).filter(|d| !d.as_os_str().is_empty()).map(|d| d.canonicalize().unwrap_or(d));
    GIVEN.with_borrow(|given| given.iter().cloned().chain(ink_path).collect())
}

struct ImportDirs(Vec<PathBuf>);

impl ImportDirs {
    fn set(dirs: &[PathBuf]) -> Self {
        let dirs = dirs.iter().filter(|d| !d.as_os_str().is_empty()).map(|d| d.canonicalize().unwrap_or_else(|_| d.clone())).collect();
        Self(GIVEN.with_borrow_mut(|g| std::mem::replace(g, dirs)))
    }
}

impl Drop for ImportDirs {
    fn drop(&mut self) {
        GIVEN.with_borrow_mut(|g| *g = std::mem::take(&mut self.0));
    }
}

pub(super) fn canonical(path: &Path) -> std::path::PathBuf {
    path.canonicalize().unwrap_or_else(|_| {
        let dir = path.parent().map(|d| if d.as_os_str().is_empty() { Path::new(".") } else { d });
        dir.and_then(|d| d.canonicalize().ok()).zip(path.file_name()).map_or_else(|| path.to_path_buf(), |(d, n)| d.join(n))
    })
}

pub fn import_path(base: &Path, p: &str) -> (std::path::PathBuf, Vec<std::path::PathBuf>) {
    let there = |f: &Path| f.exists() || !matches!(family::member_of(f), Ok(None));
    let beside = base.join(p);
    if there(&beside) || Path::new(p).is_absolute() {
        return (beside, vec![]);
    }
    let mut tried = vec![beside.clone()];
    for f in import_dirs().into_iter().map(|d| d.join(p)) {
        if there(&f) {
            return (f, tried);
        }
        tried.push(f);
    }
    tried.remove(0);
    (beside, tried)
}

fn source_name(path: &Path) -> String {
    for d in import_dirs() {
        if let Ok(rel) = path.strip_prefix(&d)
            && !rel.as_os_str().is_empty()
        {
            return format!("imp:{}", rel.to_string_lossy().replace(std::path::MAIN_SEPARATOR, "/"));
        }
    }
    format!("raw:{}", path.display())
}

pub fn shown(path: &Path) -> String {
    // Canonicalize only the parent: a file symlink stays in its directory and a virtual family member (`POL-1997.ink`) resolves.
    let real = path
        .file_name()
        .and_then(|name| {
            let dir = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
            dir.canonicalize().ok().map(|d| d.join(name))
        })
        .unwrap_or_else(|| path.canonicalize().unwrap_or_else(|_| path.to_path_buf()));
    match import_dirs().iter().find_map(|d| real.strip_prefix(d).ok().filter(|r| !r.as_os_str().is_empty())) {
        // Backslashes start escapes in a model.
        Some(r) => r.to_string_lossy().replace(std::path::MAIN_SEPARATOR, "/"),
        None => path.display().to_string(),
    }
}

pub(super) fn not_read(path: &Path, e: &std::io::Error) -> String {
    let index = path.with_file_name(family::INDEX);
    match family::in_dir(path.parent().unwrap_or(Path::new(""))) {
        Ok(Some(_)) if e.kind() == std::io::ErrorKind::NotFound && path.extension().is_some_and(|x| x == "ink") => {
            format!("cannot read {}: no such file, and {} names no member {}", shown(path), shown(&index), path.file_stem().unwrap_or_default().to_string_lossy())
        }
        _ => format!("cannot read {}: {e}", shown(path)),
    }
}

pub(super) fn index_read(index: &Path) -> (std::path::PathBuf, Option<u128>) {
    (index.to_path_buf(), std::fs::read(index).ok().map(|b| Doc::content_key(&b)))
}

pub(super) fn sibling(path: &Path, written: &str) -> Option<String> {
    let name = path.file_name()?.to_str()?;
    let mut names: Vec<String> = std::fs::read_dir(path.parent()?).ok()?.filter_map(|e| e.ok()?.file_name().into_string().ok()).collect();
    if let Ok(Some((fams, _))) = family::in_dir(path.parent()?) {
        names.extend(fams.names().map(|n| format!("{n}.ink")));
    }
    let found = near(name, names.iter().map(String::as_str)).into_iter().next()?;
    let dir = written.rsplit_once('/').map_or("", |(d, _)| d);
    Some(format!("did you mean \"{dir}{}{found}\"?", if dir.is_empty() { "" } else { "/" }))
}

impl Doc {
    fn empty(registry: &'static Registry) -> Doc {
        Doc {
            solved: HashMap::new(),
            registry,
            g: Graph::new(),
            params_of: Default::default(),
            params: Vec::new(),
            texts: Vec::new(),
            refused: Vec::new(),
            fonts: Default::default(),
            cases: Vec::new(),
            defs: Vec::new(),
            fns: HashMap::new(),
            bodies: Vec::new(),
            assemblies: Vec::new(),
            arg_defs: HashMap::new(),
            built: HashMap::new(),
            args: Env::new(),
            asserts: Vec::new(),
            requires: Vec::new(),
            claim_declarations: HashMap::new(),
            ext: Vec::new(),
            solves: Vec::new(),
            published: Vec::new(),
            wanted: HashSet::new(),
            provided: Default::default(),
            follow: Default::default(),
            t_span: None,
            placed: HashMap::new(),
            placed_labels: HashMap::new(),
            imported: HashMap::new(),
            set_at: HashMap::new(),
            parsed: HashMap::new(),
            std_imported: false,
            json: HashMap::new(),
            json_by_loc: HashMap::new(),
            sources_read: Vec::new(),
            files_read: Vec::new(),
            load_warnings: Vec::new(),
            dropped_limits: HashMap::new(),
            param_said: HashMap::new(),
            param_requirements: HashMap::new(),
            checks: Vec::new(),
            checks_seen: HashSet::new(),
            calls: Vec::new(),
            solved_params: HashSet::new(),
            found_from: Vec::new(),
            ranged: Vec::new(),
            allowances: Vec::new(),
            allowance_next: HashMap::new(),
            typical_seen: std::cell::Cell::new((0, false)),
            value_bounds: HashMap::new(),
            param_exact: HashMap::new(),
            held: HashMap::new(),
            rated: Vec::new(),
            unsolved: None,
            unsolved_t: Vec::new(),
            conditions: Vec::new(),
            magnitudes: Vec::new(),
            claim_materials: false,
            bound: None,
            placed_fields: HashMap::new(),
            warped: Vec::new(),
            warps: HashMap::new(),
            xyz_read: HashMap::new(),
            integrand_of: None,
            file: Rc::from(""),
            scope: Scope::STD,
            files: vec![SourceFile::new(Rc::from("std"), "std".into(), None, ".".into())],
            running: Vec::new(),
            origin: HashMap::new(),
            depth: 0,
            inputs: Vec::new(),
            import_depth: 0,
            overrides: Vec::new(),
            baked: Default::default(),
            materialized: Default::default(),
            covered: Vec::new(),
            load_t: Vec::new(),
            undefined_at_load: Default::default(),
            shape_of: HashMap::new(),
            form_at: String::new(),
            wild_written: None,
            form_name: String::new(),
            building: None,
            local_assembly: None,
            own_frame: false,
            source: None,
            coordinates_of: None,
            states: false,
            state_t: None,
            coords: Vec::new(),
            coordinate_params: Vec::new(),
            member: None,
        }
    }

    pub fn load_file_in(registry: &'static Registry, path: &Path, overrides: &[(String, Given)]) -> R<Doc> {
        Self::load_file_reads(registry, path, overrides).map_err(|(e, _)| e)
    }

    pub fn load_file_reads(registry: &'static Registry, path: &Path, overrides: &[(String, Given)]) -> Result<Doc, (InkError, Vec<(std::path::PathBuf, Option<u128>)>)> {
        Self::read_file(registry, path, overrides, false, &[])
    }

    pub fn load_file_importing(registry: &'static Registry, path: &Path, overrides: &[(String, Given)], dirs: &[std::path::PathBuf]) -> R<Doc> {
        Self::read_file(registry, path, overrides, false, dirs).map_err(|(e, _)| e)
    }

    pub fn given_import_dirs(&self) -> &[std::path::PathBuf] {
        self.source.as_ref().map_or(&[], |o| &o.import_dirs)
    }

    pub(super) fn read_file(
        registry: &'static Registry,
        path: &Path,
        overrides: &[(String, Given)],
        claim_materials: bool,
        dirs: &[std::path::PathBuf],
    ) -> Result<Doc, (InkError, Vec<(std::path::PathBuf, Option<u128>)>)> {
        let _dirs = ImportDirs::set(dirs);
        let base = path.parent().unwrap_or(Path::new("."));
        let index = path.parent().unwrap_or(Path::new("")).join(family::INDEX);
        let member = family::member_of(path).map_err(|e| (InkError::msg(e), vec![(path.to_path_buf(), None), index_read(&index)]))?;
        let src = if let Some(m) = &member {
            std::fs::read_to_string(&m.family).map_err(|e| (InkError::msg(format!("cannot read {}: {e}", shown(&m.family))), vec![(m.family.clone(), None)]))?
        } else {
            std::fs::read_to_string(path).map_err(|e| {
                let error = InkError { hint: sibling(path, &path.display().to_string()), ..InkError::msg(not_read(path, &e)) };
                (error, vec![(path.to_path_buf(), None), index_read(&index)])
            })?
        };
        let origin = Origin { src, name: shown(path), path: path.to_path_buf(), base: base.to_path_buf(), member, import_dirs: dirs.to_vec(), polygons: Default::default() };
        Self::load_origin(registry, origin, overrides, None, claim_materials)
    }

    pub(super) fn read(&mut self, name: &str, path: Option<&Path>, bytes: &[u8]) {
        let key = path.map(source_name);
        let label = key.as_deref().unwrap_or(name);
        let mut fp = graph::Fingerprint::default();
        fp.str(label).word(bytes.len() as u64).raw(bytes);
        self.sources_read.push(fp.value());
        self.files_read.extend(path.map(|p| (p.to_path_buf(), Some(Doc::content_key(bytes)))));
    }

    pub(crate) fn member_record(&mut self, path: &Path) -> Result<Option<serde_json::Value>, String> {
        if path.extension().is_none_or(|x| x != "json") {
            return Ok(None);
        }
        let Some(m) = family::member_of(&path.with_extension("ink"))? else { return Ok(None) };
        self.member_read(&m);
        self.files_read.push((path.to_path_buf(), None));
        Ok(Some(m.record))
    }

    pub(super) fn member_read(&mut self, m: &family::Member) {
        self.files_read.extend([(m.family.with_file_name(format!("{}.ink", m.name)), None), (m.index.clone(), Some(m.content))]);
        let mut fp = graph::Fingerprint::default();
        fp.str(&format!("{}#{}", shown(&m.index), m.name)).str(&m.record.to_string());
        self.sources_read.push(fp.value());
    }

    pub(crate) fn read_again(&mut self, path: &Path) {
        if !self.files_read.iter().any(|(f, _)| f == path) {
            match std::fs::read(path) {
                Ok(bytes) => self.read("", Some(path), &bytes),
                Err(_) => self.files_read.push((path.to_path_buf(), None)),
            }
        }
    }

    pub fn content_key(bytes: &[u8]) -> u128 {
        graph::Fingerprint::default().word(bytes.len() as u64).raw(bytes).value()
    }

    pub fn files_read(&self) -> &[(std::path::PathBuf, Option<u128>)] {
        &self.files_read
    }

    pub fn sources(&self) -> u128 {
        let mut fp = graph::Fingerprint::default();
        fp.word(self.sources_read.len() as u64);
        self.sources_read.iter().for_each(|k| _ = fp.key(*k));
        fp.value()
    }

    pub fn load_str_in(registry: &'static Registry, src: &str, name: &str, base: &Path, overrides: &[(String, Given)]) -> R<Doc> {
        let origin = Origin {
            src: src.to_string(),
            name: name.to_string(),
            path: name.into(),
            base: base.to_path_buf(),
            member: None,
            import_dirs: Vec::new(),
            polygons: Default::default(),
        };
        Self::load_origin(registry, origin, overrides, None, false).map_err(|(e, _)| e)
    }

    pub fn with_coordinates(&self, target: &str) -> R<Doc> {
        self.reloader().ok_or_else(|| InkError::msg("only a document loaded from a source can be loaded again"))?.with_coordinates(target)
    }

    pub fn states(&self) -> bool {
        self.states
    }

    pub fn reloader(&self) -> Option<Reload> {
        Some(Reload { registry: self.registry, origin: self.source.clone()?, overrides: self.overrides.clone() })
    }

    pub(super) fn load_origin(
        registry: &'static Registry,
        origin: Origin,
        overrides: &[(String, Given)],
        coordinates_of: Option<(String, bool)>,
        claim_materials: bool,
    ) -> Result<Doc, (InkError, Vec<(std::path::PathBuf, Option<u128>)>)> {
        let _dirs = ImportDirs::set(&origin.import_dirs);
        let mut d = Doc::empty(registry);
        d.claim_materials = claim_materials;
        d.overrides = overrides.to_vec();
        d.file = Rc::from(origin.name.as_str());
        (d.coordinates_of, d.states) = coordinates_of.map_or((None, false), |(t, s)| (Some(t), s));
        d.source = Some(origin.clone());
        d.member = origin.member.clone();
        let mut read = d.run_source_as(&origin.src, &origin.name, Some(&origin.path), &origin.base, None, Vec::new()).map(|_| ());
        d.parsed.clear();
        if read.is_ok() && !d.refused.is_empty() {
            return Ok(d);
        }
        if read.is_ok()
            && let Some((k, _)) = d.overrides.iter().find(|(_, g)| g.case.is_some() && g.text.is_none() && g.value.is_nan())
        {
            read = Err(InkError::msg(crate::claims::cases_not_everywhere(k, "is declared at the params' values but not at this combination")));
        }
        if read.is_ok() {
            d.rate_joints();
        }
        d.scope = Scope { file: 1 };
        if read.is_ok() && d.coordinates_of.is_none() {
            read = registry.packages.iter().try_for_each(|p| {
                let mut r = Reader::new(&mut d);
                p.finish(&mut r)
            });
        }
        let unsolved = d.unsolved.take().or_else(|| {
            let mut used: Vec<(usize, String)> = d.materialized.borrow().iter().map(|(&k, site)| (k, site.clone())).collect();
            used.sort();
            used.into_iter().find_map(|(k, site)| {
                let (_, e) = d.unsolved_t.iter().find(|(i, _)| d.solves_under(&[k]).contains(i))?;
                Some(InkError {
                    hint: Some(format!(
                        "'{}' is used at load time at {site}, where t = 0. Use it as a field (solved again at each moment), or make the solve close at t = 0",
                        d.params[k].name
                    )),
                    ..e.clone()
                })
            })
        });
        let read = read.and_then(|()| if unsolved.is_none() { d.check_conditions(&d.load_ctx(), None, &[], true, None) } else { Ok(()) });
        let failed = match (read, unsolved) {
            (Ok(()), None) => return Ok(d),
            (Ok(()), Some(u)) => u,
            (Err(e), None) => e,
            (Err(mut e), Some(u)) => {
                let note = format!("before this, at {}:{}: {}. What reads its unknowns after it gets no solution", u.file, u.line, u.message);
                e.hint = Some(e.hint.map_or(note.clone(), |h| format!("{h}; {note}")));
                e
            }
        };
        Err((failed, d.files_read))
    }

    pub(super) fn load_ctx(&self) -> Ctx {
        let mut params = self.load_params();
        for i in (0..self.solves.len()).filter(|&i| self.provided_always(i)) {
            if self.provide_one(i, &mut params, 0.0).is_err() {
                break;
            }
        }
        Ctx::new(0.0, params)
    }

    pub(super) fn load_ctx_for(&self, roots: &[NodeId]) -> Ctx {
        let mut params = self.load_params();
        for i in self.solves_read(roots) {
            if self.provide_one(i, &mut params, 0.0).is_err() {
                break;
            }
        }
        Ctx::new(0.0, params)
    }

    pub(super) fn load_params(&self) -> Vec<f64> {
        let mut params: Vec<f64> = self.params.iter().map(|p| p.default).collect();
        for (k, v) in &self.overrides {
            if let Some(i) = self.params.iter().position(|p| p.name == *k) {
                params[i] = v.value;
            }
        }
        params
    }

    pub(super) fn run_source_as(&mut self, src: &str, name: &str, path: Option<&Path>, base: &Path, ns: Option<&str>, given: Vec<ImportValue>) -> R<usize> {
        let member = path.and(self.member.take());
        let id = if let Some(path) = path {
            let mut f = SourceFile::new(Rc::from(name), canonical(path), ns.map(str::to_string), base.to_path_buf());
            f.given = given;
            f.member = member.clone();
            f.stem = path.file_stem().and_then(|s| s.to_str()).map(str::to_owned);
            self.files.push(f);
            self.files.len() as u32 - 1
        } else {
            0
        };
        self.read(name, member.as_ref().map_or(path, |m| Some(m.family.as_path())), src.as_bytes());
        if let Some(m) = &member {
            self.member_read(m);
        }
        let saved = std::mem::replace(&mut self.file, Rc::from(name));
        let saved_scope = std::mem::replace(&mut self.scope, Scope { file: id });
        self.running.push(id);
        let forms = if path.is_none() {
            std_forms().clone()
        } else if let Some(forms) = self.parsed.get(src) {
            forms.clone()
        } else {
            let forms: std::sync::Arc<[Sexp]> =
                parse(src).map_err(|e| InkError { message: e.msg, file: name.to_string(), line: e.line, col: e.col, hint: None, called_from: Vec::new(), open: None })?.into();
            self.parsed.insert(src.to_owned(), forms.clone());
            forms
        };
        let ahead = forms
            .iter()
            .filter_map(|f| match f.list() {
                Some([h, n, ..]) if matches!(h.sym(), Some("def" | "fn" | "param" | "members")) => Some((n.sym()?.to_string(), f.line)),
                _ => None,
            })
            .collect();
        self.files[id as usize].ahead = ahead;
        self.files[id as usize].declared = top_names(&forms, self.registry);
        let r = self.run_forms(&forms, base);

        self.file = saved;
        self.scope = saved_scope;
        self.running.pop();
        r.map(|_| id as usize)
    }

    fn run_forms(&mut self, forms: &[Sexp], base: &Path) -> R<()> {
        for f in forms {
            if !self.refused.is_empty() {
                return Ok(());
            }
            if let Some((outer, var, list, body)) = author::for_parts(f) {
                let (var, values) = self.at_form(f, |d| d.for_values_in(var, list, &mut d.arg_env()))?;
                for (val, text) in values {
                    let made = author::for_made(body, outer, &var, val, text);
                    self.run_forms(&made, base)?;
                }
                continue;
            }
            self.at_form(f, |d| d.top(f, base))?;
        }
        Ok(())
    }

    fn at_form<T>(&mut self, f: &Sexp, run: impl FnOnce(&mut Self) -> R<T>) -> R<T> {
        let head: Vec<String> = f.list().unwrap_or_default().iter().take(2).filter_map(|x| x.sym().map(str::to_string)).collect();
        self.form_at = format!("{}:{} ({} ...)", self.file, f.line, head.join(" "));
        self.form_name = head.last().cloned().unwrap_or_default();
        let r = run(self)?;
        for what in self.undefined_at_load.take() {
            let w = format!("{}:{}: {what} in a number used at load time. An undefined case gives 0 (see `ink spec`)", self.file, f.line);
            self.warn_once(w);
        }
        Ok(r)
    }

    pub(super) fn load_eval(&self, f: NodeId) -> f64 {
        let (tape, ctx) = (Tape::new(&self.g, f), self.load_ctx_for(&[f]));
        let cases = ink_core::eval::undefined_cases(&tape, &ctx, &[[0.0; 3]]);
        self.undefined_at_load.borrow_mut().extend(cases.iter().map(|u| u.what));
        eval_point(&tape, &ctx, [0.0; 3])
    }

    pub(super) fn err(&self, at: &Sexp, msg: impl Into<String>) -> InkError {
        InkError { message: msg.into(), file: self.file.to_string(), line: at.line, col: at.col, hint: comment_hint(at), called_from: Vec::new(), open: None }
    }

    pub(super) fn err_hint(&self, at: &Sexp, msg: impl Into<String>, hint: Option<String>) -> InkError {
        InkError { hint: comment_hint(at).or(hint), ..self.err(at, msg) }
    }

    pub(super) fn stopped(&self, at: &Sexp) -> InkError {
        let hint = "give the call a larger time limit (timeout_s); the grids sampled are cached for the next call";
        self.err_hint(at, "the call's time limit (timeout_s) passed while loading, sampling this", Some(hint.into()))
    }
}
