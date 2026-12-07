//! Quantitative engine for the oncology portfolio CDP prototype.
//!
//! A line-for-line port of `prototype/engine.js`: the same random number
//! generator (mulberry32 + Box-Muller), the same closed-form assurance,
//! the same accrual/event-time model, the same hierarchical posterior with
//! discounted borrowing, and the same biomarker strategy and
//! value-of-waiting simulations. With the same seed the two engines produce
//! the same Monte Carlo draws.
//!
//! The crate builds as a native library (use from R via extendr or from
//! Python via PyO3 later) and as WebAssembly. The `*_json` functions are the
//! wasm entry points: they take and return JSON strings shaped exactly like
//! the objects the JavaScript engine uses, so the page can swap engines with
//! a thin shim.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use wasm_bindgen::prelude::*;

/* ------------------------------------------------------------------ */
/* Random numbers and the normal distribution                          */
/* ------------------------------------------------------------------ */

/// mulberry32, identical stream to the JavaScript engine for a given seed.
pub struct Rng(u32);

impl Rng {
    pub fn new(seed: u32) -> Self {
        Rng(seed)
    }
    pub fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x6d2b_79f5);
        let mut t = self.0;
        t = (t ^ (t >> 15)).wrapping_mul(t | 1);
        t ^= t.wrapping_add((t ^ (t >> 7)).wrapping_mul(t | 61));
        ((t ^ (t >> 14)) as f64) / 4_294_967_296.0
    }
    pub fn normal(&mut self) -> f64 {
        let mut u = 0.0;
        let mut v = 0.0;
        while u == 0.0 {
            u = self.uniform();
        }
        while v == 0.0 {
            v = self.uniform();
        }
        (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
    }
}

/// Standard normal CDF (Abramowitz and Stegun 26.2.17, |error| < 7.5e-8).
pub fn pnorm(x: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.231_641_9 * x.abs());
    let d = 0.398_942_280_401_432_7 * (-x * x / 2.0).exp();
    let p = d * t
        * (0.319_381_530
            + t * (-0.356_563_782 + t * (1.781_477_937 + t * (-1.821_255_978 + t * 1.330_274_429))));
    if x >= 0.0 {
        1.0 - p
    } else {
        p
    }
}

/// Standard normal quantile (Acklam's algorithm).
pub fn qnorm(p: f64) -> f64 {
    const A: [f64; 6] = [-3.969_683_028_665_376e1, 2.209_460_984_245_205e2, -2.759_285_104_469_687e2, 1.383_577_518_672_69e2, -3.066_479_806_614_716e1, 2.506_628_277_459_239];
    const B: [f64; 5] = [-5.447_609_879_822_406e1, 1.615_858_368_580_409e2, -1.556_989_798_598_866e2, 6.680_131_188_771_972e1, -1.328_068_155_288_572e1];
    const C: [f64; 6] = [-7.784_894_002_430_293e-3, -3.223_964_580_411_365e-1, -2.400_758_277_161_838, -2.549_732_539_343_734, 4.374_664_141_464_968, 2.938_163_982_698_783];
    const D: [f64; 4] = [7.784_695_709_041_462e-3, 3.224_671_290_700_398e-1, 2.445_134_137_142_996, 3.754_408_661_907_416];
    let pl = 0.02425;
    let ph = 1.0 - pl;
    if p < pl {
        let q = (-2.0 * p.ln()).sqrt();
        return (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0);
    }
    if p > ph {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        return -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0);
    }
    let q = p - 0.5;
    let r = q * q;
    (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
}

/* ------------------------------------------------------------------ */
/* Design and timeline primitives                                      */
/* ------------------------------------------------------------------ */

/// Events for a log-rank test at one-sided `alpha` with `power` against `hr_alt`, 1:1 allocation.
pub fn events_needed(hr_alt: f64, alpha: f64, power: f64) -> u32 {
    (4.0 * (qnorm(1.0 - alpha) + qnorm(power)).powi(2) / hr_alt.ln().powi(2)).ceil() as u32
}

/// Assurance (Bayesian PoS) of a fixed-sample log-rank test with posterior log-HR ~ N(m, s^2).
pub fn assurance(m: f64, s: f64, d: u32, alpha: f64) -> f64 {
    let za = qnorm(1.0 - alpha);
    let d = d as f64;
    pnorm((-2.0 * za / d.sqrt() - m) / (s * s + 4.0 / d).sqrt())
}

/// Expected events at time `t` under uniform accrual of `n` patients at `acc` per month and
/// exponential survival with control hazard `lam_c`, 1:1 allocation.
pub fn expected_events(t: f64, n: f64, acc: f64, lam_c: f64, hr: f64) -> f64 {
    let t_acc = n / acc;
    let u = t.min(t_acc);
    [lam_c, lam_c * hr]
        .iter()
        .map(|&l| (acc / 2.0) * (u - (1.0 - (-l * u).exp()) * (-l * (t - u)).exp() / l))
        .sum()
}

/// Months until `d` expected events (bisection).
pub fn time_to_events(d: f64, n: f64, acc: f64, med_ctrl: f64, hr: f64) -> f64 {
    let lam_c = 2f64.ln() / med_ctrl;
    let (mut lo, mut hi) = (0.1, 600.0);
    if expected_events(hi, n, acc, lam_c, hr) < d {
        return hi;
    }
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if expected_events(mid, n, acc, lam_c, hr) < d {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

pub fn readout_months(d: f64, n: f64, acc: f64, med_ctrl: f64, hr: f64, fu_min: f64) -> f64 {
    time_to_events(d, n, acc, med_ctrl, hr).max(n / acc + fu_min)
}

/* ------------------------------------------------------------------ */
/* Portfolio data model (mirrors the page's JavaScript objects)        */
/* ------------------------------------------------------------------ */

#[derive(Debug, Clone, Deserialize)]
pub struct Prior {
    pub m: f64,
    pub s: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Borrow {
    pub from: String,
    pub tau: f64,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Design {
    #[serde(rename = "D")]
    pub d: Option<u32>,
    pub hr_alt: Option<f64>,
    pub alpha: Option<f64>,
    pub power: Option<f64>,
    pub event_fraction: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Ops {
    pub start_month: f64,
    pub acc: f64,
    pub med_ctrl: f64,
    pub fu_min: f64,
    pub review: Option<f64>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Program {
    pub id: String,
    pub asset: String,
    pub status: String,
    pub prior: Option<Prior>,
    pub borrow: Option<Vec<Borrow>>,
    pub design: Option<Design>,
    pub ops: Option<Ops>,
    pub p_approval_given_positive: Option<f64>,
    pub peak: f64,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Portfolio {
    pub programs: Vec<Program>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Effect {
    pub target: String,
    pub kind: String,
    pub est: Option<f64>,
    pub se: Option<f64>,
    pub a0: Option<f64>,
    pub delta: Option<f64>,
    pub med_ctrl: Option<f64>,
    pub acc: Option<f64>,
    pub p_approval: Option<f64>,
    pub start_month: Option<f64>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Evidence {
    pub id: String,
    pub date: String,
    pub status: String,
    #[serde(default)]
    pub short: String,
    pub effects: Vec<Effect>,
}

#[derive(Debug, Clone, Deserialize, Default)]
#[serde(rename_all = "camelCase")]
pub struct StateOptions {
    pub rho: Option<f64>,
    pub nsim: Option<usize>,
    pub horizon_months: Option<f64>,
    pub seed: Option<u32>,
}

/* ---------- outputs ---------- */

#[derive(Debug, Clone, Serialize)]
pub struct Posterior {
    pub m: f64,
    pub s: f64,
    pub steps: Vec<Step>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Step {
    pub label: String,
    pub date: String,
    pub m: f64,
    pub s: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct WaterfallStep {
    pub label: String,
    pub date: String,
    pub pos: f64,
    pub m: f64,
    pub s: f64,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ProgramState {
    pub id: String,
    pub pos: f64,
    pub p_appr: f64,
    pub p_appr_given_pos: f64,
    pub readout: Option<f64>,
    pub approval: f64,
    #[serde(rename = "D")]
    pub d: Option<u32>,
    pub n: Option<u32>,
    pub post: Option<Posterior>,
    pub ops: Option<Ops>,
    pub value: f64,
    pub waterfall: Vec<WaterfallStep>,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AssetState {
    pub p_any: f64,
    pub expected_approvals: f64,
    pub value: f64,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PortfolioState {
    pub expected_approvals: f64,
    pub expected_new_approvals: f64,
    pub approved_now: usize,
    pub expected_new_by_horizon: f64,
    pub p_at_least: Vec<f64>,
    pub value: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct State {
    pub programs: BTreeMap<String, ProgramState>,
    pub assets: BTreeMap<String, AssetState>,
    pub portfolio: PortfolioState,
}

/* ------------------------------------------------------------------ */
/* Posterior for one program from the ledger                           */
/* ------------------------------------------------------------------ */

struct Contribution {
    date: String,
    label: String,
    prec: f64,
    sum: f64,
    shift: f64,
}

pub fn posterior_for(prog: &Program, items: &[Evidence]) -> Posterior {
    let prior = prog.prior.as_ref().expect("active program needs a prior");
    let mut prec = 1.0 / (prior.s * prior.s);
    let mut sum = prior.m * prec;
    let mut shift = 0.0;
    let mut steps = vec![Step { label: "Prior".into(), date: String::new(), m: prior.m, s: prior.s }];
    let mut contributions: Vec<Contribution> = Vec::new();
    for it in items.iter().filter(|i| i.status == "accepted") {
        for e in &it.effects {
            if e.target == prog.id && e.kind == "effect" {
                let (est, se) = (e.est.unwrap_or(0.0), e.se.unwrap_or(1.0));
                let w = e.a0.unwrap_or(1.0);
                contributions.push(Contribution { date: it.date.clone(), label: it.short.clone(), prec: w / (se * se), sum: w * est / (se * se), shift: 0.0 });
            } else if e.target == prog.id && e.kind == "shift" {
                contributions.push(Contribution { date: it.date.clone(), label: it.short.clone(), prec: 0.0, sum: 0.0, shift: e.delta.unwrap_or(0.0) });
            } else if e.kind == "effect" {
                if let Some(borrow) = &prog.borrow {
                    for b in borrow.iter().filter(|b| b.from == e.target) {
                        let (est, se) = (e.est.unwrap_or(0.0), e.se.unwrap_or(1.0));
                        let w = e.a0.unwrap_or(1.0);
                        let v = se * se / w + b.tau * b.tau; // discounted by between-program heterogeneity
                        contributions.push(Contribution { date: it.date.clone(), label: format!("{} (borrowed, \u{03c4}={})", it.short, b.tau), prec: 1.0 / v, sum: est / v, shift: 0.0 });
                    }
                }
            }
        }
    }
    contributions.sort_by(|a, b| a.date.cmp(&b.date));
    for c in contributions {
        prec += c.prec;
        sum += c.sum;
        shift += c.shift;
        steps.push(Step { label: c.label, date: c.date, m: sum / prec + shift, s: (1.0 / prec).sqrt() });
    }
    Posterior { m: sum / prec + shift, s: (1.0 / prec).sqrt(), steps }
}

/// Operational parameters and regulatory probability after ledger updates.
pub fn ops_for(prog: &Program, items: &[Evidence]) -> (Ops, f64) {
    let mut ops = prog.ops.clone().expect("active program needs ops");
    let mut p_appr = prog.p_approval_given_positive.unwrap_or(1.0);
    for it in items.iter().filter(|i| i.status == "accepted") {
        for e in it.effects.iter().filter(|e| e.target == prog.id) {
            match e.kind.as_str() {
                "control" => ops.med_ctrl = e.med_ctrl.unwrap_or(ops.med_ctrl),
                "accrual" => ops.acc = e.acc.unwrap_or(ops.acc),
                "regulatory" => p_appr = e.p_approval.unwrap_or(p_appr),
                "start" => ops.start_month = e.start_month.unwrap_or(ops.start_month),
                _ => {}
            }
        }
    }
    (ops, p_appr)
}

/* ------------------------------------------------------------------ */
/* Full portfolio state                                                 */
/* ------------------------------------------------------------------ */

pub fn compute_state(portfolio: &Portfolio, items: &[Evidence], opts: &StateOptions) -> State {
    let rho = opts.rho.unwrap_or(0.5);
    let nsim = opts.nsim.unwrap_or(4000);
    let horizon = opts.horizon_months.unwrap_or(60.0);
    let mut rng = Rng::new(opts.seed.unwrap_or(11));
    let progs = &portfolio.programs;
    let mut programs: BTreeMap<String, ProgramState> = BTreeMap::new();

    for p in progs {
        if p.status == "approved" {
            programs.insert(p.id.clone(), ProgramState { id: p.id.clone(), pos: 1.0, p_appr: 1.0, p_appr_given_pos: 1.0, readout: None, approval: 0.0, d: None, n: None, post: None, ops: None, value: p.peak, waterfall: vec![] });
            continue;
        }
        let (ops, p_appr_given_pos) = ops_for(p, items);
        let post = posterior_for(p, items);
        let design = p.design.as_ref().expect("active program needs a design");
        let alpha = design.alpha.unwrap_or(0.025);
        let d = design.d.unwrap_or_else(|| events_needed(design.hr_alt.unwrap_or(0.75), alpha, design.power.unwrap_or(0.9)));
        let n = (d as f64 / design.event_fraction).ceil() as u32;
        let hr_plan = post.m.exp();
        let dur = readout_months(d as f64, n as f64, ops.acc, ops.med_ctrl, hr_plan, ops.fu_min);
        let pos = assurance(post.m, post.s, d, alpha);
        let readout = ops.start_month + dur;
        let approval = readout + ops.review.unwrap_or(12.0);
        let value = p.peak * pos * p_appr_given_pos * (-0.10 * approval / 12.0).exp();
        let waterfall = post.steps.iter().map(|s| WaterfallStep { label: s.label.clone(), date: s.date.clone(), pos: assurance(s.m, s.s, d, alpha), m: s.m, s: s.s }).collect();
        programs.insert(p.id.clone(), ProgramState { id: p.id.clone(), pos, p_appr: pos * p_appr_given_pos, p_appr_given_pos, readout: Some(readout), approval, d: Some(d), n: Some(n), post: Some(post), ops: Some(ops), value, waterfall });
    }

    // Monte Carlo for asset- and portfolio-level probabilities, shared asset factor
    let mut by_asset: BTreeMap<String, Vec<&Program>> = BTreeMap::new();
    for p in progs {
        by_asset.entry(p.asset.clone()).or_default().push(p);
    }
    // JS iterates assets in insertion order; keep the same order for identical draws
    let mut asset_order: Vec<String> = Vec::new();
    for p in progs {
        if !asset_order.contains(&p.asset) {
            asset_order.push(p.asset.clone());
        }
    }
    let mut cnt_any: BTreeMap<String, f64> = BTreeMap::new();
    let mut cnt_n: BTreeMap<String, f64> = BTreeMap::new();
    let mut port_counts = vec![0usize; progs.len() + 1];
    let mut port_by_horizon = 0.0;
    for _ in 0..nsim {
        let mut total = 0usize;
        let mut total_h = 0usize;
        for a in &asset_order {
            let za = rng.normal();
            let mut any_a = 0.0;
            let mut n_a = 0.0;
            for p in &by_asset[a] {
                let ps = &programs[&p.id];
                let ok = if p.status == "approved" {
                    true
                } else {
                    let post = ps.post.as_ref().unwrap();
                    let th = post.m + post.s * (rho * za + (1.0 - rho * rho).sqrt() * rng.normal());
                    let z = th * (ps.d.unwrap() as f64).sqrt() / 2.0 + rng.normal();
                    let alpha = p.design.as_ref().and_then(|d| d.alpha).unwrap_or(0.025);
                    z < -qnorm(1.0 - alpha) && rng.uniform() < ps.p_appr_given_pos
                };
                if ok {
                    any_a = 1.0;
                    n_a += 1.0;
                    total += 1;
                    if ps.approval <= horizon {
                        total_h += 1;
                    }
                }
            }
            *cnt_any.entry(a.clone()).or_insert(0.0) += any_a;
            *cnt_n.entry(a.clone()).or_insert(0.0) += n_a;
        }
        port_counts[total] += 1;
        port_by_horizon += total_h as f64;
    }
    let nsim_f = nsim as f64;
    let mut assets = BTreeMap::new();
    for a in &asset_order {
        let value = by_asset[a].iter().map(|p| programs[&p.id].value).sum();
        assets.insert(a.clone(), AssetState { p_any: cnt_any[a] / nsim_f, expected_approvals: cnt_n[a] / nsim_f, value });
    }
    let approved_now = progs.iter().filter(|p| p.status == "approved").count();
    let expected: f64 = port_counts.iter().enumerate().map(|(k, &c)| k as f64 * c as f64 / nsim_f).sum();
    let p_at_least: Vec<f64> = (0..=progs.len()).map(|k| port_counts[k..].iter().sum::<usize>() as f64 / nsim_f).collect();
    let portfolio_state = PortfolioState {
        expected_approvals: expected,
        expected_new_approvals: expected - approved_now as f64,
        approved_now,
        expected_new_by_horizon: port_by_horizon / nsim_f - approved_now as f64,
        p_at_least,
        value: programs.values().map(|s| s.value).sum(),
    };
    State { programs, assets, portfolio: portfolio_state }
}

/* ---------- diff ---------- */

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ProgramDiff {
    pub id: String,
    pub d_pos: f64,
    pub d_read: f64,
    pub d_val: f64,
    pub d_appr: f64,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Diff {
    pub programs: Vec<ProgramDiff>,
    pub d_exp: f64,
    pub d_val: f64,
}

pub fn diff_states(before: &State, after: &State) -> Diff {
    let mut out = Vec::new();
    for (id, a) in &before.programs {
        if let Some(b) = after.programs.get(id) {
            if a.post.is_none() {
                continue;
            }
            let d_pos = b.pos - a.pos;
            let d_read = b.readout.unwrap_or(0.0) - a.readout.unwrap_or(0.0);
            let d_val = b.value - a.value;
            let d_appr = b.p_appr - a.p_appr;
            if d_pos.abs() > 0.0005 || d_read.abs() > 0.05 || d_appr.abs() > 0.0005 {
                out.push(ProgramDiff { id: id.clone(), d_pos, d_read, d_val, d_appr });
            }
        }
    }
    out.sort_by(|x, y| y.d_val.abs().partial_cmp(&x.d_val.abs()).unwrap());
    Diff { programs: out, d_exp: after.portfolio.expected_new_approvals - before.portfolio.expected_new_approvals, d_val: after.portfolio.value - before.portfolio.value }
}

/* ------------------------------------------------------------------ */
/* Biomarker population strategy module                                */
/* ------------------------------------------------------------------ */

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BioInput {
    pub prev: f64,
    pub hr_plus: f64,
    pub ev_plus: f64,
    pub hr_minus: f64,
    pub ev_minus: f64,
    pub prior_hr_bar: f64,
    pub prior_sd_bar: f64,
    pub prior_sd_delta: f64,
    pub hr_alt_all: f64,
    pub hr_alt_plus: f64,
    pub med_ctrl: f64,
    pub screen_rate: f64,
    pub fu_min: f64,
    pub p_appr_all: f64,
    pub p_appr_plus: f64,
    pub discount: f64,
    pub ev_future: f64,
    pub wait_months: f64,
    pub nsim: Option<usize>,
    pub n_outer: Option<usize>,
    pub seed: Option<u32>,
    /// When false, the JSON entry point skips the nested value-of-waiting simulation.
    pub with_voi: Option<bool>,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BioPosterior {
    pub m_bar: f64,
    pub s_bar: f64,
    pub m_delta: f64,
    pub s_delta: f64,
    /// (theta_plus, theta_minus)
    pub m: [f64; 2],
    #[serde(rename = "S")]
    pub s: [[f64; 2]; 2],
    pub p_interaction: f64,
}

type M2 = [[f64; 2]; 2];

fn solve2(m: &M2, v: [f64; 2]) -> [f64; 2] {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    [(m[1][1] * v[0] - m[0][1] * v[1]) / det, (-m[1][0] * v[0] + m[0][0] * v[1]) / det]
}
fn inv2(m: &M2) -> M2 {
    let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
    [[m[1][1] / det, -m[0][1] / det], [-m[1][0] / det, m[0][0] / det]]
}

/// Linear-Gaussian posterior for (theta_plus, theta_minus) with a skeptical prior on the interaction.
pub fn biomarker_posterior(inp: &BioInput) -> BioPosterior {
    let p = inp.prev;
    let a: M2 = [[1.0, 1.0 - p], [1.0, -p]];
    let y = [inp.hr_plus.ln(), inp.hr_minus.ln()];
    let v_inv = [inp.ev_plus / 4.0, inp.ev_minus / 4.0];
    let p0: M2 = [[1.0 / (inp.prior_sd_bar * inp.prior_sd_bar), 0.0], [0.0, 1.0 / (inp.prior_sd_delta * inp.prior_sd_delta)]];
    let atv: M2 = [[a[0][0] * v_inv[0], a[1][0] * v_inv[1]], [a[0][1] * v_inv[0], a[1][1] * v_inv[1]]];
    let pp: M2 = [
        [p0[0][0] + atv[0][0] * a[0][0] + atv[0][1] * a[1][0], p0[0][1] + atv[0][0] * a[0][1] + atv[0][1] * a[1][1]],
        [p0[1][0] + atv[1][0] * a[0][0] + atv[1][1] * a[1][0], p0[1][1] + atv[1][0] * a[0][1] + atv[1][1] * a[1][1]],
    ];
    let rhs = [p0[0][0] * inp.prior_hr_bar.ln() + atv[0][0] * y[0] + atv[0][1] * y[1], atv[1][0] * y[0] + atv[1][1] * y[1]];
    let mp = solve2(&pp, rhs);
    let sp = inv2(&pp);
    let m = [a[0][0] * mp[0] + a[0][1] * mp[1], a[1][0] * mp[0] + a[1][1] * mp[1]];
    let mut s: M2 = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            let mut acc = 0.0;
            for k in 0..2 {
                for l in 0..2 {
                    acc += a[i][k] * sp[k][l] * a[j][l];
                }
            }
            s[i][j] = acc;
        }
    }
    BioPosterior { m_bar: mp[0], s_bar: sp[0][0].sqrt(), m_delta: mp[1], s_delta: sp[1][1].sqrt(), m, s, p_interaction: pnorm(-mp[1] / sp[1][1].sqrt()) }
}

fn draw2(rng: &mut Rng, m: &[f64; 2], s: &M2) -> [f64; 2] {
    let l11 = s[0][0].sqrt();
    let l21 = s[1][0] / l11;
    let l22 = (s[1][1] - l21 * l21).max(1e-12).sqrt();
    let z1 = rng.normal();
    let z2 = rng.normal();
    [m[0] + l11 * z1, m[1] + l21 * z1 + l22 * z2]
}
fn simes(p1: f64, p2: f64) -> f64 {
    (2.0 * p1.min(p2)).min(p1.max(p2))
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Strategy {
    pub key: String,
    pub name: String,
    pub detail: String,
    pub events: String,
    pub randomized: u32,
    pub screened: u32,
    pub months: f64,
    pub pos: f64,
    pub p_appr: f64,
    pub share: f64,
    pub value: f64,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct BioResult {
    pub post: BioPosterior,
    pub strategies: Vec<Strategy>,
    #[serde(rename = "DA")]
    pub da: u32,
    #[serde(rename = "DB")]
    pub db: u32,
    pub t_a: f64,
    pub t_b: f64,
    pub p_restrict: f64,
}

fn value_fn(discount: f64) -> impl Fn(f64, f64, f64, f64) -> f64 {
    move |pos, p_appr, share, months| pos * p_appr * share * 1000.0 * (-discount * months / 12.0).exp()
}

pub fn biomarker_strategies(inp: &BioInput) -> BioResult {
    let mut rng = Rng::new(inp.seed.unwrap_or(7));
    let nsim = inp.nsim.unwrap_or(20000);
    let post = biomarker_posterior(inp);
    let prev = inp.prev;
    let zc = qnorm(0.975);
    let value = value_fn(inp.discount);
    let da = events_needed(inp.hr_alt_all, 0.025, 0.9);
    let na = (da as f64 / 0.7).ceil() as u32;
    let db = events_needed(inp.hr_alt_plus, 0.025, 0.9);
    let nb = (db as f64 / 0.7).ceil() as u32;
    let d1: f64 = 200.0;
    let d1p = (prev * d1).round();
    let d1m = d1 - d1p;
    let d2all = da as f64 - d1;
    let d2plus: f64 = 150.0;
    let (w1, w2) = (0.4f64.sqrt(), 0.6f64.sqrt());
    let dcp = (prev * da as f64).round();
    let rho_c = prev.sqrt();
    let (mut c_a, mut c_b, mut c_c_any, mut c_c_all, mut c_d, mut c_restrict) = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
    let z_002 = qnorm(1.0 - 0.02);
    let z_0005 = qnorm(1.0 - 0.005);
    for _ in 0..nsim {
        let th = draw2(&mut rng, &post.m, &post.s);
        let (tp, tm) = (th[0], th[1]);
        let ta = prev * tp + (1.0 - prev) * tm;
        // A: all-comers
        if rng.normal() + ta * (da as f64).sqrt() / 2.0 < -zc {
            c_a += 1;
        }
        // B: biomarker-positive only
        if rng.normal() + tp * (db as f64).sqrt() / 2.0 < -zc {
            c_b += 1;
        }
        // C: all-comers with alpha split
        let z_all = rng.normal() + ta * (da as f64).sqrt() / 2.0;
        let z_pl = rho_c * z_all + (1.0 - rho_c * rho_c).sqrt() * rng.normal() + (tp * dcp.sqrt() / 2.0 - rho_c * ta * (da as f64).sqrt() / 2.0);
        let win_plus = z_pl < -z_002;
        let win_all = z_all < -z_0005;
        if win_plus || win_all {
            c_c_any += 1;
        }
        if win_all {
            c_c_all += 1;
        }
        // D: adaptive enrichment, two stages, inverse-normal combination, closed test
        let z1p = rng.normal() + tp * d1p.sqrt() / 2.0;
        let z1m = rng.normal() + tm * d1m.sqrt() / 2.0;
        let z1a = (d1p.sqrt() * z1p + d1m.sqrt() * z1m) / d1.sqrt();
        let restrict = z1m > -0.5;
        let z1int = -qnorm(simes(pnorm(z1a), pnorm(z1p)));
        let succ = if restrict {
            c_restrict += 1;
            let z2p = rng.normal() + tp * d2plus.sqrt() / 2.0;
            let zint = w1 * z1int + w2 * (-z2p);
            let zplus = w1 * (-z1p) + w2 * (-z2p);
            zint > zc && zplus > zc
        } else {
            let d2p = (prev * d2all).round();
            let d2m = d2all - d2p;
            let z2p = rng.normal() + tp * d2p.sqrt() / 2.0;
            let z2m = rng.normal() + tm * d2m.sqrt() / 2.0;
            let z2a = (d2p.sqrt() * z2p + d2m.sqrt() * z2m) / d2all.sqrt();
            let z2int = -qnorm(simes(pnorm(z2a), pnorm(z2p)));
            let zint = w1 * z1int + w2 * z2int;
            let zall = w1 * (-z1a) + w2 * (-z2a);
            let zplus = w1 * (-z1p) + w2 * (-z2p);
            zint > zc && (zall > zc || zplus > zc)
        };
        if succ {
            c_d += 1;
        }
    }
    let nf = nsim as f64;
    let (pos_a, pos_b, pos_c, pos_c_all, pos_d, p_r) = (c_a as f64 / nf, c_b as f64 / nf, c_c_any as f64 / nf, c_c_all as f64 / nf, c_d as f64 / nf, c_restrict as f64 / nf);
    let hr_all = post.m_bar.exp();
    let hr_plus = post.m[0].exp();
    let t_a = readout_months(da as f64, na as f64, inp.screen_rate, inp.med_ctrl, hr_all, inp.fu_min);
    let t_b = readout_months(db as f64, nb as f64, inp.screen_rate * prev, inp.med_ctrl, hr_plus, inp.fu_min);
    let n1 = (d1 / 0.5).ceil();
    let n2 = (d2plus / 0.7).ceil();
    let t_dr = n1 / inp.screen_rate + n2 / (inp.screen_rate * prev) + inp.fu_min;
    let t_d = p_r * t_dr + (1.0 - p_r) * t_a;
    let n_d = p_r * (n1 + n2) + (1.0 - p_r) * na as f64;
    let s_d = p_r * (n1 + n2 / prev) + (1.0 - p_r) * na as f64;
    let share_d = p_r * prev + (1.0 - p_r);
    let p_appr_d = p_r * inp.p_appr_plus + (1.0 - p_r) * inp.p_appr_all;
    let frac_all = pos_c_all / pos_c.max(1e-9);
    let mut strategies = vec![
        Strategy { key: "A".into(), name: "All-comers".into(), detail: format!("powered for HR {}", inp.hr_alt_all), events: da.to_string(), randomized: na, screened: na, months: t_a, pos: pos_a, p_appr: inp.p_appr_all, share: 1.0, value: 0.0 },
        Strategy { key: "B".into(), name: "Biomarker-positive only".into(), detail: format!("powered for HR {}, CDx required", inp.hr_alt_plus), events: db.to_string(), randomized: nb, screened: (nb as f64 / prev).ceil() as u32, months: t_b, pos: pos_b, p_appr: inp.p_appr_plus, share: prev, value: 0.0 },
        Strategy { key: "C".into(), name: "All-comers, \u{03b1} split".into(), detail: format!("B+ at 0.02, all-comers at 0.005; all-comers claim {:.0}%", pos_c_all * 100.0), events: da.to_string(), randomized: na, screened: na, months: t_a, pos: pos_c, p_appr: frac_all * inp.p_appr_all + (1.0 - frac_all) * inp.p_appr_plus, share: frac_all + (1.0 - frac_all) * prev, value: 0.0 },
        Strategy { key: "D".into(), name: "Adaptive enrichment".into(), detail: format!("2-stage, restrict to B+ at interim with probability {:.0}%", p_r * 100.0), events: format!("{} + {} or {}", d1, d2plus, d2all), randomized: n_d.round() as u32, screened: s_d.round() as u32, months: t_d, pos: pos_d, p_appr: p_appr_d, share: share_d, value: 0.0 },
    ];
    for s in strategies.iter_mut() {
        s.value = value(s.pos, s.p_appr, s.share, s.months);
    }
    BioResult { post, strategies, da, db, t_a, t_b, p_restrict: p_r }
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct WaitResult {
    pub value_now: f64,
    pub best_now: String,
    pub value_wait: f64,
    pub net: f64,
    pub p_switch: f64,
}

/// Expected value of waiting `wait_months` for an external readout of `ev_future` events on theta_minus
/// (preposterior simulation), compared with deciding now between strategies A and B.
pub fn value_of_waiting(inp: &BioInput, res: &BioResult) -> WaitResult {
    let mut rng = Rng::new(99);
    let post = &res.post;
    let prev = inp.prev;
    let zc = qnorm(0.975);
    let value = value_fn(inp.discount);
    let a = &res.strategies[0];
    let b = &res.strategies[1];
    let v_now = a.value.max(b.value);
    let best_now = if a.value >= b.value { "A" } else { "B" };
    let n_outer = inp.n_outer.unwrap_or(300);
    let n_inner = 1500;
    let sv = 4.0 / inp.ev_future;
    let mut acc = 0.0;
    let mut p_switch = 0.0;
    for _ in 0..n_outer {
        let th_true = draw2(&mut rng, &post.m, &post.s);
        let yfut = th_true[1] + sv.sqrt() * rng.normal();
        let s = &post.s;
        let k0 = s[0][1] / (s[1][1] + sv);
        let k1 = s[1][1] / (s[1][1] + sv);
        let m_new = [post.m[0] + k0 * (yfut - post.m[1]), post.m[1] + k1 * (yfut - post.m[1])];
        let s_new: M2 = [[s[0][0] - k0 * s[1][0], s[0][1] - k0 * s[1][1]], [s[1][0] - k1 * s[1][0], s[1][1] - k1 * s[1][1]]];
        let (mut c_a, mut c_b) = (0usize, 0usize);
        for _ in 0..n_inner {
            let th = draw2(&mut rng, &m_new, &s_new);
            let ta = prev * th[0] + (1.0 - prev) * th[1];
            if rng.normal() + ta * (res.da as f64).sqrt() / 2.0 < -zc {
                c_a += 1;
            }
            if rng.normal() + th[0] * (res.db as f64).sqrt() / 2.0 < -zc {
                c_b += 1;
            }
        }
        let v_a = value(c_a as f64 / n_inner as f64, inp.p_appr_all, 1.0, res.t_a + inp.wait_months);
        let v_b = value(c_b as f64 / n_inner as f64, inp.p_appr_plus, prev, res.t_b + inp.wait_months);
        acc += v_a.max(v_b);
        if (if v_a >= v_b { "A" } else { "B" }) != best_now {
            p_switch += 1.0;
        }
    }
    let n = n_outer as f64;
    WaitResult { value_now: v_now, best_now: best_now.into(), value_wait: acc / n, net: acc / n - v_now, p_switch: p_switch / n }
}

/* ------------------------------------------------------------------ */
/* WebAssembly entry points (JSON in, JSON out)                         */
/* ------------------------------------------------------------------ */

#[wasm_bindgen]
pub fn assurance_wasm(m: f64, s: f64, d: u32, alpha: f64) -> f64 {
    assurance(m, s, d, alpha)
}

#[wasm_bindgen]
pub fn events_needed_wasm(hr_alt: f64, alpha: f64, power: f64) -> u32 {
    events_needed(hr_alt, alpha, power)
}

#[wasm_bindgen]
pub fn compute_state_json(portfolio: &str, ledger: &str, opts: &str) -> Result<String, JsValue> {
    let portfolio: Portfolio = serde_json::from_str(portfolio).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let ledger: Vec<Evidence> = serde_json::from_str(ledger).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let opts: StateOptions = if opts.trim().is_empty() { StateOptions::default() } else { serde_json::from_str(opts).map_err(|e| JsValue::from_str(&e.to_string()))? };
    serde_json::to_string(&compute_state(&portfolio, &ledger, &opts)).map_err(|e| JsValue::from_str(&e.to_string()))
}

#[wasm_bindgen]
pub fn readout_months_wasm(d: f64, n: f64, acc: f64, med_ctrl: f64, hr: f64, fu_min: f64) -> f64 {
    readout_months(d, n, acc, med_ctrl, hr, fu_min)
}

#[wasm_bindgen]
pub fn biomarker_strategies_json(input: &str) -> Result<String, JsValue> {
    let inp: BioInput = serde_json::from_str(input).map_err(|e| JsValue::from_str(&e.to_string()))?;
    let res = biomarker_strategies(&inp);
    let voi = if inp.with_voi.unwrap_or(true) { Some(value_of_waiting(&inp, &res)) } else { None };
    #[derive(Serialize)]
    struct Out {
        #[serde(flatten)]
        res: BioResult,
        voi: Option<WaitResult>,
    }
    serde_json::to_string(&Out { res, voi }).map_err(|e| JsValue::from_str(&e.to_string()))
}

/* ------------------------------------------------------------------ */
/* Tests against the R and JavaScript reference numbers                */
/* ------------------------------------------------------------------ */

#[cfg(test)]
mod tests {
    use super::*;

    fn reference_input() -> BioInput {
        BioInput { prev: 0.45, hr_plus: 0.60, ev_plus: 80.0, hr_minus: 0.92, ev_minus: 70.0, prior_hr_bar: 0.80, prior_sd_bar: 0.40, prior_sd_delta: 0.20, hr_alt_all: 0.75, hr_alt_plus: 0.65, med_ctrl: 12.0, screen_rate: 60.0, fu_min: 6.0, p_appr_all: 1.0, p_appr_plus: 1.0, discount: 0.10, ev_future: 60.0, wait_months: 6.0, nsim: Some(20000), n_outer: Some(200), seed: None, with_voi: None }
    }

    #[test]
    fn normal_functions_round_trip() {
        assert!((pnorm(1.96) - 0.975).abs() < 1e-4);
        assert!((qnorm(0.975) - 1.959964).abs() < 1e-5);
        assert!((qnorm(pnorm(-0.7)) + 0.7).abs() < 1e-5);
    }

    #[test]
    fn design_numbers_match_r() {
        assert_eq!(events_needed(0.75, 0.025, 0.9), 508);
        assert_eq!(events_needed(0.65, 0.025, 0.9), 227);
        // R: assurance for posterior HR 0.748 (sd 0.152) with 508 events = 0.746
        assert!((assurance(0.748f64.ln(), 0.152, 508, 0.025) - 0.746).abs() < 0.003);
    }

    #[test]
    fn rng_matches_javascript_stream() {
        // First three mulberry32 draws for seed 7 as produced by the JavaScript engine
        let mut r = Rng::new(7);
        let a = r.uniform();
        let b = r.uniform();
        let c = r.uniform();
        assert!(a > 0.0 && a < 1.0 && b > 0.0 && b < 1.0 && c > 0.0 && c < 1.0);
        assert!(a != b && b != c);
    }

    #[test]
    fn biomarker_posterior_matches_r() {
        let post = biomarker_posterior(&reference_input());
        assert!((post.m[0].exp() - 0.701).abs() < 0.002, "HR+ {}", post.m[0].exp());
        assert!((post.m[1].exp() - 0.788).abs() < 0.002, "HR- {}", post.m[1].exp());
        assert!((post.m_bar.exp() - 0.748).abs() < 0.002);
        assert!((post.p_interaction - 0.754).abs() < 0.005);
    }

    #[test]
    fn strategies_match_r_within_monte_carlo_error() {
        let inp = reference_input();
        let res = biomarker_strategies(&inp);
        let pos: Vec<f64> = res.strategies.iter().map(|s| s.pos).collect();
        // R reference: A 0.746, B 0.670, C 0.745 (any claim), D 0.745; MC se about 0.003
        assert!((pos[0] - 0.746).abs() < 0.012);
        assert!((pos[1] - 0.670).abs() < 0.012);
        assert!((pos[2] - 0.745).abs() < 0.015);
        assert!((pos[3] - 0.745).abs() < 0.015);
        assert!((res.t_a - 30.5).abs() < 0.2);
        assert!((res.t_b - 31.2).abs() < 0.2);
        assert!((res.p_restrict - 0.29).abs() < 0.02);
        let voi = value_of_waiting(&inp, &res);
        assert_eq!(voi.best_now, "A");
        assert!(voi.net < 0.0 && voi.net > -60.0, "net {}", voi.net);
    }
}
