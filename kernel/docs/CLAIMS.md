# Requirements, facts and ratings

How a design says what must be true of it ("these two never touch",
"this motor is within its ratings") and gets an answer that shows its
work. What a model author writes and reads back is the reference's:
[IR.md](IR.md), Facts and requirements, and Claims: Results.

The pieces, each documented in its code:

| Crate | Is |
|---|---|
| `ink-claims` | the core: facts, rules, and the loop that answers them (stated, worked out by a rule, else asked of the tools, cheapest first); knows no geometry, physics or units |
| `ink-formula` | the table tool: a limit read off a maker's curve |
| `ink-ratings` | a loaded design as the core's facts and rules: the ratings data a part carries, its formulas (`derives`), duties, and a prover's answer as a fact |
| `ink-lang` | reads `fact` and `require` as data, and proves claims; knows nothing of the core |
| `ink-cli` | `ink require`: plugs the tools in and answers |
| `ink-effort`, `ink-study` (sim) | the motion and structural solvers as tools |

What each may depend on is checked: `crates/ink-core/tests/layers.rs`. A
solver tool depends on the core and its solver, never on another tool or
on the reader.
