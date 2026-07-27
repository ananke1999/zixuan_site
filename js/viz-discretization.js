/* ============================================================
   viz-discretization.js
   Paper 1 — Discretization in covariate-adaptive randomization.

   Live Monte Carlo, run in the browser. Two baseline covariates:
     x1 ~ N(0,1)  (continuous; the design may discretize it into K bins)
     x2 ~ Bern(.5) (already discrete)
   Outcome:  Y = tau*1{A} + 1.4*g(x1) + 0.8*x2 + N(0,1),  tau = 0.
   Estimator: unadjusted difference in arm means.

   Designs displayed
     PS     Pocock-Simon marginal minimization on the discretized margins
     HH     Hu & Hu weighted overall / marginal / within-stratum criterion
     ARM    Mahalanobis-type balancing on the raw, undiscretized x1
   Simple randomization is simulated only as the reference variance used to
   calculate relative efficiency.

   The point of the figure: which design wins depends on g, and the ranking
   flips when the analyst's model is wrong.
   ============================================================ */
(function () {
  'use strict';
  var V = window.VZ, C = V.C;
  var root = document.getElementById('viz-disc');
  if (!root) return;

  var cv = root.querySelector('canvas');
  var DESIGNS = ['CR', 'PS', 'HH', 'ARM'];
  var DISPLAY = ['PS', 'HH', 'ARM'];
  var COL = { 'PS': C.warm, 'HH': C.green, 'ARM': C.purple };

  var state = { K: 4, truth: 'wiggly', n: 400, reps: 1000, result: null, busy: false };

  /* ---------- true covariate effect ---------- */
  function g(x, truth) {
    if (truth === 'linear') return x;
    // Fixed two-level step at zero. Every allowed partition contains this cut,
    // so the discretized designs represent the true prognostic score exactly.
    if (truth === 'step') return x < 0 ? -1 : 1;
    return Math.sin(3 * x) + 0.4 * x;                       // "wiggly"
  }

  /* Zero-aligned normal-quantile bins. Each half is divided into equal-probability
     bins, which keeps the true step boundary at zero even when K is odd. */
  function cuts(K) {
    var out = [], i, left = Math.floor(K / 2), right = K - left;
    for (i = 1; i <= left; i++) out.push(V.qnorm(0.5 * i / left));
    for (i = 1; i < right; i++) out.push(V.qnorm(0.5 + 0.5 * i / right));
    return out;
  }
  function binOf(x, cp) { var b = 0; while (b < cp.length && x > cp[b]) b++; return b; }

  /* ---------- one replication ---------- */
  function replicate(rng, design, n, K, truth, cp) {
    var nStr = 2 * K, q = 0.85, i, s, b, x1, x2, toA;
    var nA = 0, nB = 0;
    var mA1 = new Int32Array(K), mB1 = new Int32Array(K);   // margin: x1 bins
    var mA2 = new Int32Array(2), mB2 = new Int32Array(2);   // margin: x2
    var sA = new Int32Array(nStr), sB = new Int32Array(nStr);
    var dx1 = 0, dx2 = 0;                                   // ARM: sum_A - sum_B
    var sumYA = 0, sumYB = 0;

    for (i = 0; i < n; i++) {
      x1 = rng.norm(); x2 = rng.u() < 0.5 ? 0 : 1;
      b = binOf(x1, cp); s = b * 2 + x2;

      if (design === 'CR') {
        toA = rng.u() < 0.5;

      } else if (design === 'PS') {
        // marginal imbalance after a hypothetical assignment, summed over margins
        var iA = Math.abs(mA1[b] + 1 - mB1[b]) + Math.abs(mA2[x2] + 1 - mB2[x2]);
        var iB = Math.abs(mA1[b] - mB1[b] - 1) + Math.abs(mA2[x2] - mB2[x2] - 1);
        toA = iA < iB ? rng.u() < q : (iA > iB ? rng.u() < 1 - q : rng.u() < 0.5);

      } else if (design === 'HH') {
        // Hu & Hu (2012): weighted overall / marginal / within-stratum imbalance
        var wo = 0.2, wm = 0.3, ws = 0.5;
        var hA = wo * Math.abs(nA + 1 - nB)
               + wm * 0.5 * (Math.abs(mA1[b] + 1 - mB1[b]) + Math.abs(mA2[x2] + 1 - mB2[x2]))
               + ws * Math.abs(sA[s] + 1 - sB[s]);
        var hB = wo * Math.abs(nA - nB - 1)
               + wm * 0.5 * (Math.abs(mA1[b] - mB1[b] - 1) + Math.abs(mA2[x2] - mB2[x2] - 1))
               + ws * Math.abs(sA[s] - sB[s] - 1);
        toA = hA < hB ? rng.u() < q : (hA > hB ? rng.u() < 1 - q : rng.u() < 0.5);

      } else {                                              // ARM, raw covariates
        // Mahalanobis-type criterion on (1, x1, x2) with a diagonal metric.
        // Including the constant balances arm sizes; var(x1) = 1, var(x2) = 1/4.
        var d0 = nA - nB;
        var aA = (d0 + 1) * (d0 + 1) + (dx1 + x1) * (dx1 + x1) + 4 * (dx2 + x2 - 0.5) * (dx2 + x2 - 0.5);
        var aB = (d0 - 1) * (d0 - 1) + (dx1 - x1) * (dx1 - x1) + 4 * (dx2 - x2 + 0.5) * (dx2 - x2 + 0.5);
        toA = aA < aB ? rng.u() < q : (aA > aB ? rng.u() < 1 - q : rng.u() < 0.5);
      }

      var gx = g(x1, truth);
      var y = 1.4 * gx + 0.8 * x2 + rng.norm();             // tau = 0 under the null
      if (toA) {
        nA++; mA1[b]++; mA2[x2]++; sA[s]++;
        dx1 += x1; dx2 += x2 - 0.5; sumYA += y;
      } else {
        nB++; mB1[b]++; mB2[x2]++; sB[s]++;
        dx1 -= x1; dx2 -= x2 - 0.5; sumYB += y;
      }
    }
    if (nA === 0 || nB === 0) return null;
    return { theta: sumYA / nA - sumYB / nB };
  }

  /* ---------- full run ---------- */
  function run(done) {
    var K = state.K, n = state.n, reps = state.reps, truth = state.truth, cp = cuts(K);
    var out = {};
    DESIGNS.forEach(function (d) { out[d] = { theta: [] }; });
    var rng = new V.RNG(20260727);

    V.chunked(reps, 25, function () {
      for (var k = 0; k < DESIGNS.length; k++) {
        var r = replicate(rng, DESIGNS[k], n, K, truth, cp);
        if (r) out[DESIGNS[k]].theta.push(r.theta);
      }
    }, function () {
      var res = { by: {}, K: K, n: n, truth: truth };
      var varCR = null;
      DESIGNS.forEach(function (d) {
        var th = out[d].theta, s = V.sd(th);
        res.by[d] = { theta: th, sd: s };
        if (d === 'CR') varCR = s * s;
      });
      DESIGNS.forEach(function (d) { res.by[d].re = varCR / (res.by[d].sd * res.by[d].sd); });
      state.result = res;
      done();
    });
  }
  /* ---------- drawing ---------- */
  function draw(W) {
    var H = 336, g2 = V.setupCanvas(cv, W, H), r = state.result;
    if (!r) { g2.fillStyle = C.ink3; g2.font = '12px ' + V.FONT; g2.fillText('running…', 14, H / 2); return; }

    var gap = 26, leftW = Math.max(200, (W - gap) * 0.58), rightW = W - gap - leftW;
    var box = { x: 40, y: 48, w: leftW - 52, h: H - 106 };

    /* ---- left: sampling distributions of the treatment-effect estimate ---- */
    var lo = 0, hi = 0, d, i;
    for (i = 0; i < DISPLAY.length; i++) {
      var th = r.by[DISPLAY[i]].theta;
      for (var j = 0; j < th.length; j++) { if (th[j] < lo) lo = th[j]; if (th[j] > hi) hi = th[j]; }
    }
    var m = Math.max(Math.abs(lo), Math.abs(hi)) * 1.04;
    var grid = V.linspace(-m, m, 140), dens = {}, dmax = 0;
    for (i = 0; i < DISPLAY.length; i++) {
      d = V.density(r.by[DISPLAY[i]].theta, grid); dens[DISPLAY[i]] = d;
      for (j = 0; j < d.length; j++) if (d[j] > dmax) dmax = d[j];
    }
    var F = new V.Frame(g2, box, [-m, m], [0, dmax * 1.08]);
    F.axes({ xlab: 'estimated treatment effect (truth = 0)', yticks: [] });
    V.title(g2, box.x, 12, 'Sample distribution of the difference in means estimator');

    /* Method legend below the title and above the plotting region. */
    g2.font = '10.5px ' + V.FONT; g2.textAlign = 'left';
    var legendX = box.x, legendY = 31;
    DISPLAY.forEach(function (nm) {
      g2.beginPath(); g2.moveTo(legendX, legendY); g2.lineTo(legendX + 22, legendY);
      g2.strokeStyle = COL[nm]; g2.lineWidth = 2; g2.stroke();
      g2.fillStyle = C.ink2; g2.fillText(nm, legendX + 28, legendY + 3.5);
      legendX += 28 + g2.measureText(nm).width + 18;
    });

    for (i = 0; i < DISPLAY.length; i++) {
      var name = DISPLAY[i], dd = dens[name];
      g2.beginPath();
      for (j = 0; j < grid.length; j++) {
        var px = F.px(grid[j]), py = F.py(dd[j]);
        if (j === 0) g2.moveTo(px, py); else g2.lineTo(px, py);
      }
      g2.strokeStyle = COL[name];
      g2.lineWidth = 2;
      g2.stroke();
    }
    // zero reference
    g2.strokeStyle = 'rgba(34,27,20,.35)'; g2.lineWidth = 1; g2.setLineDash([2, 3]);
    g2.beginPath(); g2.moveTo(F.px(0), box.y); g2.lineTo(F.px(0), box.y + box.h); g2.stroke();
    g2.setLineDash([]);

    /* ---- right: relative efficiency vs simple randomization ---- */
    var bx = leftW + gap, bw = rightW - 12;
    V.title(g2, bx, 12, 'Efficiency gain over simple randomization');
    var maxRE = 1;
    DISPLAY.forEach(function (n2) { if (r.by[n2].re > maxRE) maxRE = r.by[n2].re; });
    maxRE = Math.max(1.25, maxRE * 1.12);
    var rows = DISPLAY, rowH = (box.h - 6) / rows.length, barH = Math.min(24, rowH * 0.56);
    var x0 = bx + 54, axW = bw - 100;              // right margin holds the "N.NN×" labels
    // 1.0 reference
    var xOne = x0 + (1 / maxRE) * axW;
    g2.strokeStyle = C.rule2; g2.lineWidth = 1; g2.setLineDash([3, 3]);
    g2.beginPath(); g2.moveTo(xOne, box.y - 2); g2.lineTo(xOne, box.y + box.h); g2.stroke();
    g2.setLineDash([]);
    g2.fillStyle = C.ink3; g2.font = '10px ' + V.FONT; g2.textAlign = 'center';
    g2.fillText('1.0', xOne, box.y + box.h + 12);

    var best = null;
    rows.forEach(function (nm) { if (!best || r.by[nm].re > r.by[best].re) best = nm; });

    rows.forEach(function (nm, k) {
      var yc = box.y + rowH * k + rowH / 2, re = r.by[nm].re;
      var w = Math.max(2, (re / maxRE) * axW);
      g2.fillStyle = COL[nm];
      g2.globalAlpha = nm === best ? 1 : 0.62;
      V.roundRect(g2, x0, yc - barH / 2, w, barH, 3); g2.fill();
      g2.globalAlpha = 1;
      g2.fillStyle = C.ink2; g2.font = (nm === best ? '600 ' : '') + '11.5px ' + V.FONT;
      g2.textAlign = 'right'; g2.fillText(nm, x0 - 8, yc);
      g2.textAlign = 'left'; g2.fillStyle = C.ink;
      g2.font = '600 11px ' + V.FONT;
      g2.fillText(re.toFixed(2) + '×', x0 + w + 6, yc);
    });
    g2.textAlign = 'left';
  }

  /* ---------- wiring ---------- */
  var redraw = V.responsive(cv, draw);
  var pending = null;
  function refresh() {
    if (state.busy) { pending = true; return; }
    state.busy = true;
    run(function () {
      state.busy = false;
      redraw(); draw(cv.parentElement.clientWidth);
      if (pending) { pending = false; refresh(); }
    });
  }

  V.slider(root, '#d-K', function (v) { state.K = v; refresh(); });
  V.slider(root, '#d-n', function (v) { state.n = v; refresh(); });
  V.seg(root, '#d-truth', function (v) { state.truth = v; refresh(); });

  refresh();
})();
