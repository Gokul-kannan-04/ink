# Local mirror of CI. Run `just ci-quick` before pushing to catch the
# same fmt/clippy/compile/test failures CI would, without a round trip.
#
# Install just with: cargo install just
# (https://github.com/casey/just) -- or just copy the commands below.
# On Windows, run these recipes from WSL or Git Bash.

# Kernel gate + tests: the fast local equivalent of the CI gate and
# check jobs (nextest when available, doctests always via cargo test).
ci-quick:
    cargo fmt --manifest-path kernel/Cargo.toml --all --check
    cargo clippy --manifest-path kernel/Cargo.toml --workspace --all-targets -- -D warnings
    cargo check --manifest-path kernel/Cargo.toml --workspace --all-targets
    cd kernel && cargo test --doc
    cd kernel && if command -v cargo-nextest >/dev/null 2>&1; then cargo nextest run --cargo-profile test; else cargo test; fi

# Simulation packages: fmt, clippy and the quick CPU test set.
sim-quick:
    cargo fmt --manifest-path sim/Cargo.toml --all --check
    cargo clippy --manifest-path sim/Cargo.toml --workspace --all-targets -- -D warnings
    cd sim && ./cpu-test.sh --quick

# Everything ci-quick covers, plus the slow validation set
# (kernel/benchmarks/run.sh). This is the full CI validation job.
ci-full: ci-quick
    cd kernel && benchmarks/run.sh
