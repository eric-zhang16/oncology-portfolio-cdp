/* Portfolio CDP prototype: quantitative engine (pure functions, no DOM).
   Runs in the browser (window.Engine) and in node (module.exports) for checks. */
(function (root, factory) {
  if (typeof module === "object" && module.exports) module.exports = factory();
  else root.Engine = factory();
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  /* ---------- random numbers and normal distribution ---------- */
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6d2b79f5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  function randn(r) {
    let u = 0, v = 0;
    while (u === 0) u = r();
    while (v === 0) v = r();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }
  function pnorm(x) {
    // Abramowitz and Stegun 26.2.17, abs error < 7.5e-8
    const t = 1 / (1 + 0.2316419 * Math.abs(x));
    const d = 0.3989422804014327 * Math.exp(-x * x / 2);
    const p = d * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
    return x >= 0 ? 1 - p : p;
  }
  function qnorm(p) {
    // Acklam's algorithm
    const a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    const b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01];
    const c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    const d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
    const pl = 0.02425, ph = 1 - pl;
    let q, r;
    if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    if (p > ph) { q = Math.sqrt(-2 * Math.log(1 - p)); return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    q = p - 0.5; r = q * q;
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  }

  /* ---------- design and timeline primitives ---------- */
  function eventsNeeded(hrAlt, alpha, power) {
    alpha = alpha == null ? 0.025 : alpha; power = power == null ? 0.9 : power;
    return Math.ceil(4 * Math.pow(qnorm(1 - alpha) + qnorm(power), 2) / Math.pow(Math.log(hrAlt), 2));
  }
  // Assurance (Bayesian PoS) for a fixed-sample log-rank test, posterior log-HR ~ N(m, s^2)
  function assurance(m, s, D, alpha) {
    alpha = alpha == null ? 0.025 : alpha;
    const za = qnorm(1 - alpha);
    return pnorm((-2 * za / Math.sqrt(D) - m) / Math.sqrt(s * s + 4 / D));
  }
  // Expected events at time t: uniform accrual of n patients at acc/month, exponential survival, 1:1
  function expectedEvents(t, n, acc, lamC, hr) {
    const Tacc = n / acc, u = Math.min(t, Tacc);
    let tot = 0;
    [lamC, lamC * hr].forEach(function (l) { tot += (acc / 2) * (u - (1 - Math.exp(-l * u)) * Math.exp(-l * (t - u)) / l); });
    return tot;
  }
  function timeToEvents(D, n, acc, medCtrl, hr) {
    const lamC = Math.log(2) / medCtrl;
    let lo = 0.1, hi = 600;
    if (expectedEvents(hi, n, acc, lamC, hr) < D) return hi;
    for (let i = 0; i < 60; i++) { const mid = (lo + hi) / 2; if (expectedEvents(mid, n, acc, lamC, hr) < D) lo = mid; else hi = mid; }
    return (lo + hi) / 2;
  }
  function readoutMonths(D, n, acc, medCtrl, hr, fuMin) {
    return Math.max(timeToEvents(D, n, acc, medCtrl, hr), n / acc + (fuMin || 0));
  }

  /* ---------- posterior for one program from the evidence ledger ----------
     prog: {id, asset, prior:{m,s}, borrow:[{from, tau}]}
     items: evidence items; each has {id, date, status, effects:[{target, kind, ...}]}
     Returns {m, s, steps:[{label, date, m, s}]} with the sequential path for a waterfall. */
  function posteriorFor(prog, items, progs) {
    let prec = 1 / (prog.prior.s * prog.prior.s), sum = prog.prior.m * prec, shift = 0;
    const steps = [{ label: "Prior", date: "", m: prog.prior.m, s: prog.prior.s }];
    const contributions = [];
    items.forEach(function (it) {
      if (it.status !== "accepted") return;
      it.effects.forEach(function (e) {
        if (e.target === prog.id && e.kind === "effect") {
          const w = e.a0 == null ? 1 : e.a0;
          contributions.push({ date: it.date, label: it.short, prec: w / (e.se * e.se), sum: w * e.est / (e.se * e.se), shift: 0 });
        } else if (e.target === prog.id && e.kind === "shift") {
          contributions.push({ date: it.date, label: it.short, prec: 0, sum: 0, shift: e.delta });
        } else if (e.kind === "effect" && prog.borrow) {
          prog.borrow.forEach(function (b) {
            if (b.from === e.target) {
              const w = e.a0 == null ? 1 : e.a0;
              const v = e.se * e.se / w + b.tau * b.tau;   // discounted by between-program heterogeneity
              contributions.push({ date: it.date, label: it.short + " (borrowed, τ=" + b.tau + ")", prec: 1 / v, sum: e.est / v, shift: 0 });
            }
          });
        }
      });
    });
    contributions.sort(function (a, b) { return a.date < b.date ? -1 : a.date > b.date ? 1 : 0; });
    contributions.forEach(function (c) {
      prec += c.prec; sum += c.sum; shift += c.shift;
      steps.push({ label: c.label, date: c.date, m: sum / prec + shift, s: Math.sqrt(1 / prec) });
    });
    return { m: sum / prec + shift, s: Math.sqrt(1 / prec), steps: steps };
  }

  /* ---------- operational parameters after ledger updates ---------- */
  function opsFor(prog, items) {
    const ops = Object.assign({}, prog.ops);
    let pAppr = prog.pApprovalGivenPositive;
    items.forEach(function (it) {
      if (it.status !== "accepted") return;
      it.effects.forEach(function (e) {
        if (e.target !== prog.id) return;
        if (e.kind === "control") ops.medCtrl = e.medCtrl;
        if (e.kind === "accrual") ops.acc = e.acc;
        if (e.kind === "regulatory") pAppr = e.pApproval;
        if (e.kind === "start") ops.startMonth = e.startMonth;
      });
    });
    return { ops: ops, pAppr: pAppr };
  }

  /* ---------- full portfolio state ---------- */
  function computeState(portfolio, items, opts) {
    opts = opts || {};
    const rho = opts.rho == null ? 0.5 : opts.rho;      // within-asset correlation of effects
    const nsim = opts.nsim || 4000;
    const horizon = opts.horizonMonths || 60;
    const r = mulberry32(opts.seed || 11);
    const progs = portfolio.programs;
    const st = { programs: {}, assets: {}, portfolio: {} };

    progs.forEach(function (p) {
      const o = opsFor(p, items);
      const ps = { id: p.id };
      if (p.status === "approved") {
        ps.pos = 1; ps.pAppr = 1; ps.readout = null; ps.approval = 0; ps.post = null; ps.D = null;
        ps.value = p.peak;
      } else {
        const post = posteriorFor(p, items, progs);
        const D = p.design.D || eventsNeeded(p.design.hrAlt, p.design.alpha, p.design.power);
        const n = Math.ceil(D / p.design.eventFraction);
        const hrPlan = Math.exp(post.m);
        const dur = readoutMonths(D, n, o.ops.acc, o.ops.medCtrl, hrPlan, o.ops.fuMin);
        ps.post = post; ps.D = D; ps.n = n;
        ps.pos = assurance(post.m, post.s, D, p.design.alpha);
        ps.pAppr = ps.pos * o.pAppr;
        ps.pApprGivenPos = o.pAppr;
        ps.readout = o.ops.startMonth + dur;
        ps.approval = ps.readout + (o.ops.review || 12);
        ps.ops = o.ops;
        ps.value = p.peak * ps.pAppr * Math.exp(-0.10 * ps.approval / 12);
        ps.waterfall = post.steps.map(function (s) { return { label: s.label, date: s.date, pos: assurance(s.m, s.s, D, p.design.alpha), m: s.m, s: s.s }; });
      }
      st.programs[p.id] = ps;
    });

    // Monte Carlo for asset- and portfolio-level probabilities (shared asset factor)
    const assets = {}; progs.forEach(function (p) { assets[p.asset] = assets[p.asset] || []; assets[p.asset].push(p); });
    const assetIds = Object.keys(assets);
    const cnt = {}; assetIds.forEach(function (a) { cnt[a] = { any: 0, n: 0 }; });
    const portCounts = new Array(progs.length + 1).fill(0);
    let portByHorizon = 0;
    for (let i = 0; i < nsim; i++) {
      let total = 0, totalH = 0;
      assetIds.forEach(function (a) {
        const za = randn(r); let anyA = 0, nA = 0;
        assets[a].forEach(function (p) {
          const ps = st.programs[p.id]; let ok = false;
          if (p.status === "approved") ok = true;
          else {
            const th = ps.post.m + ps.post.s * (rho * za + Math.sqrt(1 - rho * rho) * randn(r));
            const z = th * Math.sqrt(ps.D) / 2 + randn(r);
            ok = z < -qnorm(1 - (p.design.alpha || 0.025)) && r() < ps.pApprGivenPos;
          }
          if (ok) { anyA = 1; nA++; total++; if (ps.approval <= horizon) totalH++; }
        });
        cnt[a].any += anyA; cnt[a].n += nA;
      });
      portCounts[total]++; portByHorizon += totalH;
    }
    assetIds.forEach(function (a) {
      st.assets[a] = { pAny: cnt[a].any / nsim, expectedApprovals: cnt[a].n / nsim,
        value: assets[a].reduce(function (acc, p) { return acc + st.programs[p.id].value; }, 0) };
    });
    const approvedNow = progs.filter(function (p) { return p.status === "approved"; }).length;
    let exp = 0; portCounts.forEach(function (c, k) { exp += k * c / nsim; });
    let pAtLeast = []; for (let k = 0; k <= progs.length; k++) { let s = 0; for (let j = k; j <= progs.length; j++) s += portCounts[j]; pAtLeast.push(s / nsim); }
    st.portfolio = {
      expectedApprovals: exp, expectedNewApprovals: exp - approvedNow, approvedNow: approvedNow,
      expectedNewByHorizon: portByHorizon / nsim - approvedNow,
      pAtLeast: pAtLeast,
      value: progs.reduce(function (acc, p) { return acc + st.programs[p.id].value; }, 0)
    };
    return st;
  }

  /* ---------- what changed between two states ---------- */
  function diffStates(before, after, portfolio) {
    const out = [];
    portfolio.programs.forEach(function (p) {
      const a = before.programs[p.id], b = after.programs[p.id];
      if (!a || !b || p.status === "approved") return;
      const dPos = b.pos - a.pos, dRead = b.readout - a.readout, dVal = b.value - a.value, dAppr = b.pAppr - a.pAppr;
      if (Math.abs(dPos) > 0.0005 || Math.abs(dRead) > 0.05 || Math.abs(dAppr) > 0.0005)
        out.push({ id: p.id, dPos: dPos, dRead: dRead, dVal: dVal, dAppr: dAppr, before: a, after: b });
    });
    out.sort(function (x, y) { return Math.abs(y.dVal) - Math.abs(x.dVal); });
    return { programs: out, portfolio: { dExp: after.portfolio.expectedNewApprovals - before.portfolio.expectedNewApprovals, dVal: after.portfolio.value - before.portfolio.value } };
  }

  /* ---------- biomarker population strategy module ----------
     Mirrors examples/biomarker_strategy_example.R. */
  function solve2(M, v) { // 2x2 solve
    const det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
    return [(M[1][1] * v[0] - M[0][1] * v[1]) / det, (-M[1][0] * v[0] + M[0][0] * v[1]) / det];
  }
  function inv2(M) {
    const det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
    return [[M[1][1] / det, -M[0][1] / det], [-M[1][0] / det, M[0][0] / det]];
  }
  function biomarkerPosterior(inp) {
    const p = inp.prev;
    // theta_plus = tb + (1-p) d ; theta_minus = tb - p d
    const A = [[1, 1 - p], [1, -p]];
    const y = [Math.log(inp.hrPlus), Math.log(inp.hrMinus)];
    const vInv = [inp.evPlus / 4, inp.evMinus / 4];
    const P0 = [[1 / (inp.priorSdBar * inp.priorSdBar), 0], [0, 1 / (inp.priorSdDelta * inp.priorSdDelta)]];
    // Ppost = P0 + A' Vinv A
    const AtV = [[A[0][0] * vInv[0], A[1][0] * vInv[1]], [A[0][1] * vInv[0], A[1][1] * vInv[1]]];
    const Pp = [[P0[0][0] + AtV[0][0] * A[0][0] + AtV[0][1] * A[1][0], P0[0][1] + AtV[0][0] * A[0][1] + AtV[0][1] * A[1][1]],
                [P0[1][0] + AtV[1][0] * A[0][0] + AtV[1][1] * A[1][0], P0[1][1] + AtV[1][0] * A[0][1] + AtV[1][1] * A[1][1]]];
    const rhs = [P0[0][0] * Math.log(inp.priorHrBar) + AtV[0][0] * y[0] + AtV[0][1] * y[1], P0[1][1] * 0 + AtV[1][0] * y[0] + AtV[1][1] * y[1]];
    const mp = solve2(Pp, rhs); const Sp = inv2(Pp);
    // map to (theta_plus, theta_minus)
    const m = [A[0][0] * mp[0] + A[0][1] * mp[1], A[1][0] * mp[0] + A[1][1] * mp[1]];
    const S = [[0, 0], [0, 0]];
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
      let s = 0; for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) s += A[i][k] * Sp[k][l] * A[j][l];
      S[i][j] = s;
    }
    return { mBar: mp[0], sBar: Math.sqrt(Sp[0][0]), mDelta: mp[1], sDelta: Math.sqrt(Sp[1][1]), m: m, S: S,
      pInteraction: pnorm(-mp[1] / Math.sqrt(Sp[1][1])) };
  }
  function draw2(r, m, S) { // Cholesky draw
    const l11 = Math.sqrt(S[0][0]), l21 = S[1][0] / l11, l22 = Math.sqrt(Math.max(S[1][1] - l21 * l21, 1e-12));
    const z1 = randn(r), z2 = randn(r);
    return [m[0] + l11 * z1, m[1] + l21 * z1 + l22 * z2];
  }
  function simes(p1, p2) { return Math.min(2 * Math.min(p1, p2), Math.max(p1, p2)); }

  function biomarkerStrategies(inp) {
    const r = mulberry32(inp.seed || 7);
    const nsim = inp.nsim || 20000;
    const post = biomarkerPosterior(inp);
    const prev = inp.prev, zc = qnorm(0.975);
    const value = function (pos, pAppr, share, months) { return pos * pAppr * share * 1000 * Math.exp(-inp.discount * months / 12); };
    const DA = eventsNeeded(inp.hrAltAll), NA = Math.ceil(DA / 0.7);
    const DB = eventsNeeded(inp.hrAltPlus), NB = Math.ceil(DB / 0.7);
    const D1 = 200, D1p = Math.round(prev * D1), D1m = D1 - D1p, D2all = DA - D1, D2plus = 150;
    const w1 = Math.sqrt(0.4), w2 = Math.sqrt(0.6);
    const DCp = Math.round(prev * DA), rhoC = Math.sqrt(prev);
    let cA = 0, cB = 0, cCany = 0, cCall = 0, cD = 0, cRestrict = 0;
    for (let i = 0; i < nsim; i++) {
      const th = draw2(r, post.m, post.S); const tp = th[0], tm = th[1], ta = prev * tp + (1 - prev) * tm;
      // A
      if (randn(r) + ta * Math.sqrt(DA) / 2 < -zc) cA++;
      // B
      if (randn(r) + tp * Math.sqrt(DB) / 2 < -zc) cB++;
      // C: all-comers trial, alpha split
      const zAll = randn(r) + ta * Math.sqrt(DA) / 2;
      const zPl = rhoC * zAll + Math.sqrt(1 - rhoC * rhoC) * randn(r) + (tp * Math.sqrt(DCp) / 2 - rhoC * ta * Math.sqrt(DA) / 2);
      const winPlus = zPl < -qnorm(1 - 0.02), winAll = zAll < -qnorm(1 - 0.005);
      if (winPlus || winAll) cCany++; if (winAll) cCall++;
      // D: adaptive enrichment
      const z1p = randn(r) + tp * Math.sqrt(D1p) / 2, z1m = randn(r) + tm * Math.sqrt(D1m) / 2;
      const z1a = (Math.sqrt(D1p) * z1p + Math.sqrt(D1m) * z1m) / Math.sqrt(D1);
      const restrict = z1m > -0.5;
      const z1int = -qnorm(simes(pnorm(z1a), pnorm(z1p)));
      let succ;
      if (restrict) {
        cRestrict++;
        const z2p = randn(r) + tp * Math.sqrt(D2plus) / 2;
        const Zint = w1 * z1int + w2 * (-z2p), Zplus = w1 * (-z1p) + w2 * (-z2p);
        succ = Zint > zc && Zplus > zc;
      } else {
        const D2p = Math.round(prev * D2all), D2m = D2all - D2p;
        const z2p = randn(r) + tp * Math.sqrt(D2p) / 2, z2m = randn(r) + tm * Math.sqrt(D2m) / 2;
        const z2a = (Math.sqrt(D2p) * z2p + Math.sqrt(D2m) * z2m) / Math.sqrt(D2all);
        const z2int = -qnorm(simes(pnorm(z2a), pnorm(z2p)));
        const Zint = w1 * z1int + w2 * z2int, Zall = w1 * (-z1a) + w2 * (-z2a), Zplus = w1 * (-z1p) + w2 * (-z2p);
        succ = Zint > zc && (Zall > zc || Zplus > zc);
      }
      if (succ) cD++;
    }
    const posA = cA / nsim, posB = cB / nsim, posC = cCany / nsim, posCall = cCall / nsim, posD = cD / nsim, pR = cRestrict / nsim;
    const hrAll = Math.exp(post.mBar), hrPlus = Math.exp(post.m[0]);
    const tA = readoutMonths(DA, NA, inp.screenRate, inp.medCtrl, hrAll, inp.fuMin);
    const tB = readoutMonths(DB, NB, inp.screenRate * prev, inp.medCtrl, hrPlus, inp.fuMin);
    const N1 = Math.ceil(D1 / 0.5);
    const tDr = N1 / inp.screenRate + Math.ceil(D2plus / 0.7) / (inp.screenRate * prev) + inp.fuMin;
    const tD = pR * tDr + (1 - pR) * tA;
    const ND = pR * (N1 + Math.ceil(D2plus / 0.7)) + (1 - pR) * NA;
    const SD = pR * (N1 + Math.ceil(D2plus / 0.7) / prev) + (1 - pR) * NA;
    const shareD = pR * prev + (1 - pR);
    const pApprD = pR * inp.pApprPlus + (1 - pR) * inp.pApprAll;
    const strategies = [
      { key: "A", name: "All-comers", detail: "powered for HR " + inp.hrAltAll, events: String(DA), randomized: NA, screened: NA, months: tA, pos: posA, pAppr: inp.pApprAll, share: 1 },
      { key: "B", name: "Biomarker-positive only", detail: "powered for HR " + inp.hrAltPlus + ", CDx required", events: String(DB), randomized: NB, screened: Math.ceil(NB / prev), months: tB, pos: posB, pAppr: inp.pApprPlus, share: prev },
      { key: "C", name: "All-comers, α split", detail: "B+ at 0.02, all-comers at 0.005; all-comers claim " + (posCall * 100).toFixed(0) + "%", events: String(DA), randomized: NA, screened: NA, months: tA, pos: posC, pAppr: posCall / Math.max(posC, 1e-9) * inp.pApprAll + (1 - posCall / Math.max(posC, 1e-9)) * inp.pApprPlus, share: posCall / Math.max(posC, 1e-9) * 1 + (1 - posCall / Math.max(posC, 1e-9)) * prev },
      { key: "D", name: "Adaptive enrichment", detail: "2-stage, restrict to B+ at interim with probability " + (pR * 100).toFixed(0) + "%", events: D1 + " + " + D2plus + " or " + D2all, randomized: Math.round(ND), screened: Math.round(SD), months: tD, pos: posD, pAppr: pApprD, share: shareD }
    ];
    strategies.forEach(function (s) { s.value = value(s.pos, s.pAppr, s.share, s.months); });
    return { post: post, strategies: strategies, DA: DA, DB: DB, tA: tA, tB: tB, pRestrict: pR };
  }

  // Expected value of waiting `waitMonths` for an external readout of `evFuture` events on theta_minus
  function valueOfWaiting(inp, res) {
    const r = mulberry32(99);
    const post = res.post, prev = inp.prev, zc = qnorm(0.975);
    const value = function (pos, pAppr, share, months) { return pos * pAppr * share * 1000 * Math.exp(-inp.discount * months / 12); };
    const A = res.strategies[0], B = res.strategies[1];
    const vNow = Math.max(A.value, B.value);
    const nOuter = inp.nOuter || 300, nInner = 1500, Sv = 4 / inp.evFuture;
    let acc = 0, pSwitch = 0;
    const bestNow = A.value >= B.value ? "A" : "B";
    for (let i = 0; i < nOuter; i++) {
      const thTrue = draw2(r, post.m, post.S);
      const yfut = thTrue[1] + Math.sqrt(Sv) * randn(r);
      // Kalman update with observation on theta_minus
      const S = post.S, k0 = S[0][1] / (S[1][1] + Sv), k1 = S[1][1] / (S[1][1] + Sv);
      const mNew = [post.m[0] + k0 * (yfut - post.m[1]), post.m[1] + k1 * (yfut - post.m[1])];
      const Snew = [[S[0][0] - k0 * S[1][0], S[0][1] - k0 * S[1][1]], [S[1][0] - k1 * S[1][0], S[1][1] - k1 * S[1][1]]];
      let cA = 0, cB = 0;
      for (let j = 0; j < nInner; j++) {
        const th = draw2(r, mNew, Snew); const ta = prev * th[0] + (1 - prev) * th[1];
        if (randn(r) + ta * Math.sqrt(res.DA) / 2 < -zc) cA++;
        if (randn(r) + th[0] * Math.sqrt(res.DB) / 2 < -zc) cB++;
      }
      const vA = value(cA / nInner, inp.pApprAll, 1, res.tA + inp.waitMonths), vB = value(cB / nInner, inp.pApprPlus, prev, res.tB + inp.waitMonths);
      acc += Math.max(vA, vB);
      if ((vA >= vB ? "A" : "B") !== bestNow) pSwitch++;
    }
    return { valueNow: vNow, bestNow: bestNow, valueWait: acc / nOuter, net: acc / nOuter - vNow, pSwitch: pSwitch / nOuter };
  }

  return { mulberry32: mulberry32, randn: randn, pnorm: pnorm, qnorm: qnorm, eventsNeeded: eventsNeeded, assurance: assurance,
    timeToEvents: timeToEvents, readoutMonths: readoutMonths, posteriorFor: posteriorFor, opsFor: opsFor, computeState: computeState,
    diffStates: diffStates, biomarkerPosterior: biomarkerPosterior, biomarkerStrategies: biomarkerStrategies, valueOfWaiting: valueOfWaiting };
});
