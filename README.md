# Oncology Portfolio CDP

An AI-enabled, Bayesian, portfolio-level clinical development planning (CDP) platform for oncology: a living development plan whose probabilities of success, timelines and population decisions update as evidence arrives.

Hypothetical assets and data throughout. Nothing here describes a real program.

## Contents

| Path | What it is |
|---|---|
| `oncology-portfolio-cdp-framework.md` | Framework proposal v0.1: architecture, knowledge representation, LLM roles, Bayesian hierarchical PoS model, biomarker population optimization, simulation and optimization, value of information, visualization, oversight, MVP and roadmap. |
| `examples/biomarker_strategy_example.R` | Base-R reference computation: posterior for biomarker subgroups with a skeptical interaction prior, four population strategies (all-comers, biomarker-positive only, alpha split, adaptive enrichment), timelines, and the expected value of waiting for external data. |
| `prototype/` | Clickable single-page prototype: portfolio map colored by PoS, evidence ledger with accept-to-update and a what-changed diff, and a decision workbench for the population strategy. `engine.js` is the JavaScript engine; `cdp_engine.js` + `cdp_engine_bg.wasm` are the Rust engine compiled to WebAssembly, loaded first with a fallback to the JavaScript engine. |
| `rust-engine/` | The Rust engine (`cdp_engine` crate): same formulas and random number stream as `engine.js`, with unit tests against the R reference numbers. Builds natively and to WebAssembly. |

## Run the prototype

Live copy on GitHub Pages: https://eric-zhang16.github.io/oncology-portfolio-cdp/

Locally, serve the folder with any static file server (a plain `file://` open blocks the wasm module; the page then falls back to the JavaScript engine):

```powershell
cd prototype
py -m http.server 8000
# then open http://localhost:8000
```

## Build the Rust engine

```powershell
cd rust-engine
cargo test --release
rustup target add wasm32-unknown-unknown
cargo install wasm-pack
wasm-pack build --target web --release
copy pkg\cdp_engine.js ..\prototype\
copy pkg\cdp_engine_bg.wasm ..\prototype\
```

See `rust-engine/README.md` for the JSON API and the page shim.

## Method in one paragraph

Each program carries a posterior for its log hazard ratio, built from a prior, its own readouts, and borrowed evidence from sibling programs (hierarchical, with a between-program variance) and external sources (power-prior weights). Probability of pivotal success is Bayesian assurance at the planned event count; approval, timing and value follow from that. A portfolio Monte Carlo with a shared asset factor gives the distribution of approvals and value. For the biomarker decision, a 2x2 linear-Gaussian posterior with a skeptical prior on the subgroup interaction feeds a simulation of four population strategies, and a preposterior analysis prices the option of waiting for an external readout.
