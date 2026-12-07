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

## Method

All effects are log hazard ratios $\theta = \log \mathrm{HR}$, with $\theta < 0$ favoring the new treatment. Every quantity below is implemented identically in `prototype/engine.js` and `rust-engine/src/lib.rs`; the R example in `examples/` is the reference.

**Design.** Events for a one-sided level-$\alpha$ test with power $1-\beta$ against $\mathrm{HR}_\text{alt}$ (Schoenfeld):

$$D = \frac{4\,(z_{1-\alpha} + z_{1-\beta})^2}{(\log \mathrm{HR}_\text{alt})^2}, \qquad n = D / \text{(event fraction)}$$

**Posterior for one program.** Normal prior $\theta \sim N(m_0, s_0^2)$, updated by precision-weighted combination of accepted evidence items. The log-rank estimate from a readout with $D_i$ events has $\mathrm{se}_i^2 \approx 4/D_i$.

- Own readout: precision $1/\mathrm{se}_i^2$.
- External evidence with power-prior weight $a_0 \in (0,1]$: precision $a_0/\mathrm{se}_i^2$.
- Evidence on a sibling program, borrowed through a hierarchical link with between-program standard deviation $\tau$: precision $1/(\mathrm{se}_i^2/a_0 + \tau^2)$.
- A "shift" item (for example a stronger comparator) adds a constant $\Delta$ to the posterior mean without changing its variance.

$$\frac{1}{s^2} = \frac{1}{s_0^2} + \sum_i w_i, \qquad m = s^2 \Big( \frac{m_0}{s_0^2} + \sum_i w_i\,\hat\theta_i \Big) + \sum_j \Delta_j$$

The ledger records the posterior after each item, which is what the per-program PoS waterfall displays.

**Probability of success (assurance).** The trial is positive when the log-rank statistic $Z = \hat\theta\sqrt{D}/2 < -z_{1-\alpha}$. Integrating over $\theta \sim N(m, s^2)$:

$$\mathrm{PoS} = \Phi\!\left( \frac{-2 z_{1-\alpha}/\sqrt{D} - m}{\sqrt{s^2 + 4/D}} \right)$$

$P(\text{approval}) = \mathrm{PoS} \times P(\text{approval} \mid \text{positive})$, where the second factor is a ledger input (regulatory evidence items change it).

**Timelines.** Uniform accrual at rate $a$ to $n$ patients, exponential survival with control median $M$ (so $\lambda_C = \log 2 / M$ and $\lambda_T = \lambda_C\,\mathrm{HR}$). Expected events at calendar time $t$, with $u = \min(t, n/a)$:

$$E(t) = \sum_{k \in \{C,T\}} \frac{a}{2}\left[ u - \frac{(1-e^{-\lambda_k u})\,e^{-\lambda_k (t-u)}}{\lambda_k} \right]$$

Readout time solves $E(t) = D$ by bisection, floored at $n/a + \text{minimum follow-up}$; approval adds a review period. Program value is $\text{peak} \times P(\text{approval}) \times e^{-r\,t_\text{approval}}$ with $r = 10\%$ a year.

**Portfolio simulation.** Monte Carlo over programs with a shared asset factor: for programs of the same asset, $\theta = m + s\,(\rho\,z_\text{asset} + \sqrt{1-\rho^2}\,z)$ with $\rho = 0.5$, then a simulated trial outcome $Z = \theta\sqrt{D}/2 + \varepsilon$. This gives the distribution of the number of approvals, $P(\geq k)$, and the probability of at least one approval per asset, which independent PoS values would overstate or understate.

**Biomarker subgroups.** With prevalence $p$ of the biomarker-high group, parameterize the two subgroup effects by an overall effect and an interaction:

$$\theta_+ = \bar\theta + (1-p)\,\delta, \qquad \theta_- = \bar\theta - p\,\delta$$

with priors $\bar\theta \sim N(\log \mathrm{HR}_0, s_{\bar\theta}^2)$ and a skeptical $\delta \sim N(0, s_\delta^2)$. Phase 2 subgroup estimates enter as $y_\pm \sim N(\theta_\pm, 4/D_\pm)$, and the posterior is the closed-form linear-Gaussian update $P_\text{post} = P_0 + A^\top V^{-1} A$, $m_\text{post} = P_\text{post}^{-1}(P_0 m_0 + A^\top V^{-1} y)$, mapped back to $(\theta_+, \theta_-)$. $P(\delta < 0)$ is reported as the posterior probability of a real interaction. The slider for $s_\delta$ is the main sensitivity: small values shrink the subgroups together.

**Population strategies.** Each strategy's PoS is the Monte Carlo average over draws $(\theta_+, \theta_-)$ from the joint posterior of its success rule:

- A, all-comers: $Z_\text{all} < -z_{0.975}$ with $\theta_\text{all} = p\,\theta_+ + (1-p)\,\theta_-$ and $D_A$ events.
- B, biomarker-high only: $Z_+ < -z_{0.975}$ with $D_B$ events in the high group alone (smaller $D_B$, slower accrual by the factor $p$).
- C, all-comers with alpha split: success if $Z_+ < -z_{0.98}$ or $Z_\text{all} < -z_{0.995}$, with $\mathrm{corr}(Z_+, Z_\text{all}) = \sqrt{p}$.
- D, adaptive enrichment: stage 1 with $D_1$ events; if the low-group stage-1 statistic is unpromising ($z_{1,-} > -0.5$) stage 2 enrolls only the high group. Stages combine by inverse-normal weights $w_1 = \sqrt{0.4}$, $w_2 = \sqrt{0.6}$, and the closed test uses Simes for the intersection hypothesis.

Strategy value is $\mathrm{PoS} \times P(\text{approval}\mid\text{positive}) \times \text{addressable share} \times e^{-r\,t_\text{readout}}$ in relative units, where share is $1$ for all-comers and $p$ for a restricted label.

**Value of waiting (preposterior analysis).** The option is to wait $w$ months for an external readout of $D_f$ events on $\theta_-$. For each outer draw of the true $(\theta_+, \theta_-)$, simulate $y_f \sim N(\theta_-, 4/D_f)$, update the joint posterior by the Kalman step $m' = m + K (y_f - m_-)$, $K = \Sigma_{\cdot -} / (\Sigma_{--} + 4/D_f)$, recompute the strategy values with timelines pushed back by $w$, and take the best. The expected value of that best decision minus the best value today is the net value of waiting; the share of outer draws where the preferred strategy changes is also reported.
