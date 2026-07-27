/* ============================================================
   viz-synthipd.js
   Paper 2 — SynthIPD: training-free synthetic individual patient data.

   The whole pipeline runs live on simulated data:

     1. Generate a "real" trial (two arms, Weibull survival, dropout +
        administrative censoring) that plays the role of the data we never see.
     2. Publish only what a paper publishes: the Kaplan-Meier curve and the
        numbers-at-risk table.
     3. Digitize the published curve two ways -
          SVG    - the step vertices are read straight out of the vector path;
          raster - the curve is only known to the nearest pixel.
     4. Reconstruct patient-level events from the digitized curve and the
        at-risk table (Guyot-style inversion of the KM estimator).
     5. Attach covariates by constrained generation so the reconstructed cohort
        reproduces the published baseline table.

   Reported back: error in recovered survival probability, recovered hazard
   ratio against the truth, and the baseline-table match.
   ============================================================ */
(function () {
  'use strict';
  var V = window.VZ, C = V.C;
  var root = document.getElementById('viz-synth');
  if (!root) return;
  var cv = root.querySelector('canvas');

  var state = { mode: 'svg', px: 420, n: 220, hr: 0.55, nrisk: 6, res: null };
  var TMAX = 48;                                   // months of follow-up shown
  var sweepCache = { key: null };                  // the resolution sweep does not depend on state.px

  /* ---------- 1. the trial we are not allowed to see ---------- */
  function simulate(rng, n, hr) {
    function arm(rate, m) {
      var a = [], i, t, cdrop, obs, ev;
      for (i = 0; i < m; i++) {
        t = Math.pow(rng.exp(rate), 1 / 1.25);      // Weibull shape 1.25
        cdrop = rng.exp(1 / 90);                    // dropout
        obs = Math.min(t, cdrop, TMAX);
        ev = (t <= cdrop && t <= TMAX) ? 1 : 0;
        a.push({ t: obs, e: ev });
      }
      a.sort(function (x, y) { return x.t - y.t; });
      return a;
    }
    var lam0 = 1 / Math.pow(26, 1.25);
    return { ctl: arm(lam0, n), trt: arm(lam0 * hr, n) };
  }

  /* ---------- 2. Kaplan-Meier ---------- */
  function km(data) {
    var s = 1, at = data.length, out = [{ t: 0, s: 1, d: 0, r: at }], i = 0;
    while (i < data.length) {
      var t = data[i].t, d = 0, m = 0;
      while (i < data.length && data[i].t === t) { d += data[i].e; m++; i++; }
      if (d > 0) { s *= (1 - d / at); out.push({ t: t, s: s, d: d, r: at }); }
      at -= m;
    }
    out.push({ t: TMAX, s: s, d: 0, r: Math.max(at, 0) });
    return out;
  }
  function evalKM(curve, t) {                       // step function, right-continuous
    var s = 1, i;
    for (i = 0; i < curve.length; i++) { if (curve[i].t > t) break; s = curve[i].s; }
    return s;
  }
  function atRiskTable(data, times) {
    return times.map(function (T) {
      var c = 0;
      for (var i = 0; i < data.length; i++) if (data[i].t >= T) c++;
      return c;
    });
  }

  /* ---------- 3. digitize the published picture ---------- */
  /* SVG: the exact step vertices are in the path data.
     Raster: we can only read the curve to the nearest pixel, in both axes. */
  function digitize(curve, mode, px) {
    var pts = [], i;
    if (mode === 'svg') {
      for (i = 0; i < curve.length; i++) pts.push({ t: curve[i].t, s: curve[i].s });
      return pts;
    }
    var W = Math.round(px * 1.5);                   // plot is 1.5x wider than tall
    for (i = 0; i <= W; i++) {
      var t = TMAX * i / W;
      var s = evalKM(curve, t);
      pts.push({ t: t, s: Math.round(s * px) / px });   // y read to the nearest pixel
    }
    // collapse to change points
    var out = [{ t: 0, s: pts[0].s }];
    for (i = 1; i < pts.length; i++) if (pts[i].s !== pts[i - 1].s) out.push(pts[i]);
    out.push({ t: TMAX, s: pts[pts.length - 1].s });
    return out;
  }

  /* ---------- 4. Guyot-style reconstruction ---------- */
  /* Inverts S(t_k)/S(t_{k-1}) = 1 - d_k/r_k interval by interval, using the
     published numbers at risk to pin down how many of the removals were
     censorings rather than events. */
  function reconstruct(dig, riskTimes, riskN) {
    var rec = [], j, k = 1, sPrev = 1;
    for (j = 0; j < riskTimes.length; j++) {
      var t0 = riskTimes[j], t1 = (j + 1 < riskTimes.length) ? riskTimes[j + 1] : TMAX;
      var r = riskN[j], rEnd = (j + 1 < riskTimes.length) ? riskN[j + 1] : 0;
      var events = [];
      while (k < dig.length && dig[k].t <= t1) {
        var s = dig[k].s;
        if (s < sPrev - 1e-12 && r > 0) {
          var d = Math.round(r * (1 - s / sPrev));
          d = Math.max(0, Math.min(d, r));
          if (d > 0) { events.push({ t: dig[k].t, d: d }); r -= d; sPrev = s; }
          else sPrev = s;
        }
        k++;
      }
      var cens = Math.max(0, r - rEnd);
      events.forEach(function (e) { for (var q = 0; q < e.d; q++) rec.push({ t: e.t, e: 1 }); });
      for (var q = 0; q < cens; q++) rec.push({ t: t0 + (t1 - t0) * (q + 0.5) / cens, e: 0 });
      r = rEnd;
    }
    rec.sort(function (a, b) { return a.t - b.t; });
    return rec;
  }

  /* ---------- 5. covariates under exact marginal constraints ---------- */
  var TARGETS = [
    { k: 'Age, mean (SD)', type: 'num',  mean: 62.4, sd: 8.1 },
    { k: 'Male, %',        type: 'bin',  p: 0.552, rho: 0.10 },
    { k: 'ISS stage III, %', type: 'bin', p: 0.280, rho: 0.34 },
    { k: 'High-risk cytogenetics, %', type: 'bin', p: 0.195, rho: 0.42 }
  ];
  function attachCovariates(rows, rng) {
    var n = rows.length, i;
    if (!n) return [];
    // latent score, higher = shorter survival
    var rank = rows.map(function (r, idx) { return { i: idx, t: r.t }; })
                   .sort(function (a, b) { return a.t - b.t; });
    var u = new Float64Array(n);
    rank.forEach(function (o, pos) { u[o.i] = (pos + 0.5) / n; });      // uniform by survival rank

    var out = [];
    TARGETS.forEach(function (T) {
      if (T.type === 'num') {
        var z = [], m = 0, s2 = 0;
        for (i = 0; i < n; i++) { z.push(V.qnorm(u[i]) * 0.28 + rng.norm()); }
        m = V.mean(z); s2 = V.sd(z);
        var vals = z.map(function (v) { return T.mean + T.sd * (v - m) / s2; });   // exact mean & SD
        out.push({ k: T.k,
                   target: T.mean.toFixed(1) + ' (' + T.sd.toFixed(1) + ')',
                   got: V.mean(vals).toFixed(1) + ' (' + V.sd(vals).toFixed(1) + ')' });
      } else {
        // exactly round(p*n) positives, tilted toward shorter survival by rho
        var score = [];
        for (i = 0; i < n; i++) score.push({ i: i, v: T.rho * V.qnorm(u[i]) + Math.sqrt(1 - T.rho * T.rho) * rng.norm() });
        score.sort(function (a, b) { return b.v - a.v; });
        var want = Math.round(T.p * n), x = new Float64Array(n);
        for (i = 0; i < want; i++) x[score[i].i] = 1;
        var got = want / n;
        out.push({ k: T.k, target: (T.p * 100).toFixed(1), got: (got * 100).toFixed(1) });
      }
    });
    return out;
  }

  /* ---------- assemble ---------- */
  function compute() {
    var rng = new V.RNG(80808);
    var trial = simulate(rng, state.n, state.hr);
    var kc = km(trial.ctl), kt = km(trial.trt);
    var times = [], i;
    for (i = 0; i < state.nrisk; i++) times.push(TMAX * i / state.nrisk);
    var rc = atRiskTable(trial.ctl, times), rt = atRiskTable(trial.trt, times);

    function pipeline(curve, riskN, mode, px) {
      var dig = digitize(curve, mode, px);
      var rec = reconstruct(dig, times, riskN);
      return { dig: dig, rec: rec, recKM: km(rec.map(function (r) { return { t: r.t, e: r.e }; })) };
    }
    var pc = pipeline(kc, rc, state.mode, state.px);
    var pt = pipeline(kt, rt, state.mode, state.px);

    /* Error in recovered survival probability, on a fixed grid.  Both curves are
       already sorted in time, so one forward pass suffices per curve. */
    var GRID = 240, gpts = new Float64Array(GRID), j;
    for (j = 0; j < GRID; j++) gpts[j] = TMAX * (j + 0.5) / GRID;
    function onGrid(curve) {
      var out = new Float64Array(GRID), s = 1, ci = 0;
      for (var q = 0; q < GRID; q++) {
        while (ci < curve.length && curve[ci].t <= gpts[q]) { s = curve[ci].s; ci++; }
        out[q] = s;
      }
      return out;
    }
    function maeG(a, b) {
      var s = 0;
      for (var q = 0; q < GRID; q++) s += Math.abs(a[q] - b[q]);
      return s / GRID;
    }
    var trueC = onGrid(kc), trueT = onGrid(kt);
    var err = 0.5 * (maeG(trueC, onGrid(pc.recKM)) + maeG(trueT, onGrid(pt.recKM)));

    function rebuild(curve, riskN, mode, px) {
      return km(reconstruct(digitize(curve, mode, px), times, riskN)
                .map(function (r) { return { t: r.t, e: r.e }; }));
    }
    /* Error as a function of raster resolution.  A single trial gives a jagged
       curve because the pixel grid interacts erratically with the rounding in the
       reconstruction, so this is averaged over several independent trials.  It does
       not depend on the resolution the user has selected, so it is cached. */
    var key = state.n + '|' + state.hr + '|' + state.nrisk, sweep, svgErr;
    if (sweepCache.key === key) {
      sweep = sweepCache.sweep; svgErr = sweepCache.svgErr;
    } else {
      var NRES = 18, NREP = 12, acc = new Float64Array(NRES), svgAcc = 0;
      var srng = new V.RNG(51501), si, tri, kcS, ktS, rcS, rtS, tcS, ttS;
      for (si = 0; si < NREP; si++) {
        if (si === 0) { kcS = kc; ktS = kt; rcS = rc; rtS = rt; tcS = trueC; ttS = trueT; }
        else {
          tri = simulate(srng, state.n, state.hr);
          kcS = km(tri.ctl); ktS = km(tri.trt);
          rcS = atRiskTable(tri.ctl, times); rtS = atRiskTable(tri.trt, times);
          tcS = onGrid(kcS); ttS = onGrid(ktS);
        }
        for (i = 0; i < NRES; i++) {
          var p = Math.round(80 * Math.pow(2000 / 80, i / (NRES - 1)));
          acc[i] += 0.5 * (maeG(tcS, onGrid(rebuild(kcS, rcS, 'raster', p)))
                         + maeG(ttS, onGrid(rebuild(ktS, rtS, 'raster', p)))) / NREP;
        }
        svgAcc += 0.5 * (maeG(tcS, onGrid(rebuild(kcS, rcS, 'svg', 0)))
                       + maeG(ttS, onGrid(rebuild(ktS, rtS, 'svg', 0)))) / NREP;
      }
      sweep = []; svgErr = svgAcc;
      for (i = 0; i < NRES; i++) sweep.push({ px: Math.round(80 * Math.pow(2000 / 80, i / (NRES - 1))), err: acc[i] });
      sweepCache = { key: key, sweep: sweep, svgErr: svgErr };
    }

    var recRows = pc.rec.concat(pt.rec);
    var cov = attachCovariates(recRows, new V.RNG(31337));

    state.res = {
      kc: kc, kt: kt, pc: pc, pt: pt, times: times, rc: rc, rt: rt,
      err: err, sweep: sweep, svgErr: svgErr, cov: cov
    };
  }

  /* ---------- drawing ---------- */
  function draw(W) {
    var H = 384, g = V.setupCanvas(cv, W, H), R = state.res, i;
    if (!R) return;
    var tableH = 104, topH = H - tableH - 16;
    var gap = 30, leftW = Math.max(210, (W - gap) * 0.585), rightW = W - gap - leftW;

    /* ---- KM panel ---- */
    var box = { x: 40, y: 24, w: leftW - 50, h: topH - 62 };
    var F = new V.Frame(g, box, [0, TMAX], [0, 1]);
    F.axes({ xlab: 'months', yfmt: function (v) { return (v * 100).toFixed(0) + '%'; } });

    /* Line-style legend: color continues to identify the trial arm. */
    g.font = '10.5px ' + V.FONT; g.textAlign = 'left';
    function lineLegend(x, label, col, wid) {
      var y = 11;
      g.beginPath(); g.moveTo(x, y); g.lineTo(x + 24, y);
      g.strokeStyle = col; g.lineWidth = wid; g.stroke();
      g.fillStyle = C.ink2; g.fillText(label, x + 30, y + 3.5);
      return x + 30 + g.measureText(label).width + 20;
    }
    var legendX = lineLegend(box.x, 'published curve', 'rgba(72,84,91,.26)', 6.5);
    lineLegend(legendX, 'reconstructed curve', C.ink2, 1.35);

    function step(curve, col, dash, wid) {
      g.beginPath();
      var s = 1, px0 = F.px(0);
      g.moveTo(px0, F.py(1));
      for (i = 0; i < curve.length; i++) {
        var x = F.px(Math.min(curve[i].t, TMAX));
        g.lineTo(x, F.py(s)); s = curve[i].s; g.lineTo(x, F.py(s));
      }
      g.lineTo(F.px(TMAX), F.py(s));
      g.strokeStyle = col; g.lineWidth = wid; g.setLineDash(dash); g.stroke(); g.setLineDash([]);
    }
    step(R.kc, 'rgba(184,100,42,.26)', [], 6.5);          // published, control arm
    step(R.kt, 'rgba(36,80,110,.26)', [], 6.5);           // published, treatment arm
    step(R.pc.recKM, C.warm, [], 1.35);                   // reconstruction, traced on top
    step(R.pt.recKM, C.accent, [], 1.35);
    g.font = '10.5px ' + V.FONT; g.textAlign = 'left';
    g.fillStyle = C.warm;   g.fillText('control', F.px(TMAX * .72), F.py(evalKM(R.kc, TMAX * .72)) - 10);
    g.fillStyle = C.accent; g.fillText('treatment', F.px(TMAX * .72), F.py(evalKM(R.kt, TMAX * .72)) - 10);

    /* ---- error vs resolution ---- */
    var rx = leftW + gap, rw = rightW - 14;
    var rbox = { x: rx + 40, y: 24, w: rw - 46, h: topH - 62 };
    var emax = 0;
    R.sweep.forEach(function (p) { emax = Math.max(emax, p.err); });
    emax = Math.max(emax * 1.12, 0.004);
    var RF = new V.Frame(g, rbox, [Math.log(80), Math.log(2000)], [0, emax]);
    RF.axes({
      xticks: [Math.log(100), Math.log(300), Math.log(1000)],
      xfmt: function (v) { return Math.round(Math.exp(v)) + 'px'; },
      yfmt: function (v) { return (v * 100).toFixed(1) + '%'; },
      xlab: 'height of the published figure, in pixels'
    });
    V.title(g, rx, 11, 'Reconstruction error');
    g.beginPath();
    R.sweep.forEach(function (p, k) {
      var x = RF.px(Math.log(p.px)), y = RF.py(Math.min(p.err, emax));
      if (k === 0) g.moveTo(x, y); else g.lineTo(x, y);
    });
    g.strokeStyle = C.warm; g.lineWidth = 2; g.stroke();
    // SVG reference
    g.strokeStyle = C.accent; g.lineWidth = 2; g.setLineDash([5, 3]);
    g.beginPath(); g.moveTo(rbox.x, RF.py(R.svgErr)); g.lineTo(rbox.x + rbox.w, RF.py(R.svgErr)); g.stroke();
    g.setLineDash([]);
    g.font = '10.5px ' + V.FONT;
    g.fillStyle = C.warm;   g.fillText('raster (pixels)', rbox.x + 6, rbox.y + 12);
    g.fillStyle = C.accent; g.fillText('SVG — no resolution limit', rbox.x + 6, RF.py(R.svgErr) - 9);
    if (state.mode === 'raster') {                              // marker at current setting
      var mx = RF.px(Math.log(state.px)), my = RF.py(Math.min(R.err, emax));
      g.beginPath(); g.arc(mx, my, 4.5, 0, 6.2832);
      g.fillStyle = C.warm; g.fill();
      g.strokeStyle = '#fff'; g.lineWidth = 1.5; g.stroke();
    }

    /* ---- baseline-table match ---- */
    var ty = topH + 6, cw = W - 4;
    g.strokeStyle = C.rule; g.lineWidth = 1;
    g.beginPath(); g.moveTo(2, ty + .5); g.lineTo(cw, ty + .5); g.stroke();
    V.title(g, 4, ty + 16, 'Baseline table of the synthetic cohort');
    var colK = 4, colT = Math.min(cw * 0.62, cw - 150), colG = colT + 74;
    g.font = '10px ' + V.FONT; g.fillStyle = C.ink3;
    g.fillText('reported', colT, ty + 34); g.fillText('generated', colG, ty + 34);
    g.font = '11.5px ' + V.FONT;
    R.cov.forEach(function (row, k) {
      var yy = ty + 50 + k * 15;
      g.fillStyle = C.ink2; g.fillText(row.k, colK, yy);
      g.fillStyle = C.ink3; g.fillText(row.target, colT, yy);
      g.fillStyle = C.accent; g.font = '600 11.5px ' + V.FONT;
      g.fillText(row.got, colG, yy);
      g.font = '11.5px ' + V.FONT;
    });
  }

  /* ---------- wiring ---------- */
  var redraw = V.responsive(cv, draw);
  function refresh() { compute(); draw(cv.parentElement.clientWidth); }

  var pxCtl = root.querySelector('#s-px');
  V.seg(root, '#s-mode', function (v) {
    state.mode = v;
    pxCtl.disabled = (v === 'svg');
    pxCtl.closest('.ctl').style.opacity = (v === 'svg') ? .42 : 1;
    refresh();
  });
  V.slider(root, '#s-px', function (v) { state.px = v; refresh(); },
           function (v) { return v + ' px'; });
  V.slider(root, '#s-n', function (v) { state.n = v; refresh(); });
  V.slider(root, '#s-hr', function (v) { state.hr = v / 100; refresh(); },
           function (v) { return (v / 100).toFixed(2); });
  V.slider(root, '#s-risk', function (v) { state.nrisk = v; refresh(); });

  pxCtl.disabled = true; pxCtl.closest('.ctl').style.opacity = .42;
  refresh();
})();
