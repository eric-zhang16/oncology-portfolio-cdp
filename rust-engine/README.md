# cdp_engine (Rust)

Rust port of `prototype/engine.js`. Same random number generator (mulberry32 + Box-Muller), same formulas, same JSON shapes, so the page can swap engines with a thin shim and the two engines produce the same Monte Carlo draws for a given seed.

Status: **compiled, tested and deployed** (2026-12-07, rustc 1.100, wasm-pack 0.15). `cargo test --release` passes 5 tests that check the design numbers (508 and 227 events, assurance 0.746), the biomarker posterior (HR 0.70 / 0.79 / 0.75), the four strategy PoS values, the timelines and the value of waiting against the R reference. A Node comparison of the wasm build against `engine.js` on the full prototype portfolio (baseline ledger, all evidence accepted, the what-changed diff, the decision workbench with VOI, and a sensitivity run) found zero numerical differences: the two engines produce bit-identical results for the same seed.

The prototype page (`prototype/index.html`) loads `cdp_engine.js` + `cdp_engine_bg.wasm` first and falls back to `engine.js` if the module cannot load; the header pill shows which engine is active.

## Build and test natively

```powershell
# one-time toolchain install (Windows): https://rustup.rs, then restart the shell
rustup default stable
cd c:\Users\zhangp\claude\portfolio\rust-engine
cargo test --release
```

## Build for the browser (WebAssembly)

```powershell
cargo install wasm-pack
rustup target add wasm32-unknown-unknown
wasm-pack build --target web --release
# produces pkg/cdp_engine.js and pkg/cdp_engine_bg.wasm
```

Copy `pkg/cdp_engine.js` and `pkg/cdp_engine_bg.wasm` next to `prototype/index.html` and publish them with the page. The page keeps `<script src="engine.js">` for the fallback and for `diffStates`, and a `<script type="module">` block swaps in the wasm functions through `window.__cdpUseEngine(...)` before calling `window.__cdpStart()`:

```js
const J = JSON.parse, S = JSON.stringify;
window.__cdpUseEngine({
  computeState: (portfolio, ledger, opts) => J(mod.compute_state_json(S(portfolio), S(ledger), S(opts || {}))),
  biomarkerStrategies: (inp) => J(mod.biomarker_strategies_json(S({ ...inp, withVoi: false }))),
  valueOfWaiting: (inp) => J(mod.biomarker_strategies_json(S({ ...inp, withVoi: true }))).voi,
  readoutMonths: (D, n, acc, medCtrl, hr, fuMin) => mod.readout_months_wasm(D, n, acc, medCtrl, hr, fuMin),
  assurance: (m, s, D, alpha) => mod.assurance_wasm(m, s, D, alpha ?? 0.025),
  eventsNeeded: (hr, alpha, power) => mod.events_needed_wasm(hr, alpha ?? 0.025, power ?? 0.9)
}, "Rust engine (WebAssembly)");
```

`biomarker_strategies_json` accepts an optional `withVoi` flag (default true) so the sensitivity table can skip the nested value-of-information simulation.

## Why Rust here

- One engine for three hosts: the browser (wasm), R (via `extendr`) and Python (via `PyO3`), so the portfolio model, the Shiny MVP and any batch simulation share one implementation.
- Speed for the nested value-of-information simulations, which are the heaviest part of the framework.
- Determinism: integer RNG state and no floating-point surprises across hosts.

## Layout

```
rust-engine/
  Cargo.toml
  src/lib.rs      everything: RNG, normal functions, design/timeline, posterior, state, diff,
                  biomarker strategies, value of waiting, wasm entry points, tests
```
