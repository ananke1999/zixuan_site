/* ============================================================
   viz-covariance.js
   Paper 3 — Consistent covariance estimation for stratum imbalances
             under Pocock–Simon minimization.

   Everything here is simulated live.

   Setup.  p covariates, each with L equally likely levels, so K = L^p strata.
   Patients arrive one at a time; minimization assigns each so as to reduce the
   summed squared MARGINAL imbalance, with a favored-allocation probability.

   Write D_n(s) = #{A in stratum s} - #{B in stratum s}. The heatmap shows the
   entrywise error of the plug-in bootstrap covariance estimator for D_n/sqrt(n)
   relative to a higher-precision Monte Carlo target under the true stratum pmf.

   The right panel uses the paper's variance comparison: the unadjusted robust
   test is calibrated with diag(p0), while the adjusted test plugs in the
   bootstrap covariance estimate. At treatment effect zero it reports size;
   away from zero it reports approximate two-sided power.
   ============================================================ */
(function () {
  'use strict';
  var V = window.VZ, C = V.C;
  var root = document.getElementById('viz-cov');
  if (!root) return;
  var cv = root.querySelector('canvas');

  var state = { n: 600, p: 2, L: 2, effect: 0, busy: false, res: null };
  var NPAT = 40;                                   // prognostic stratum-score patterns
  var TARGET_REPS = 5000, BOOT = 1000;
  var FAVOR = 2 / 3;                               // paper's survival-study setting
  var PROGNOSTIC_SCALE = 1.5;

  function empiricalP(rng, n, K) {
    var counts = new Float64Array(K), i;
    for (i = 0; i < n; i++) counts[rng.int(K)]++;
    for (i = 0; i < K; i++) counts[i] /= n;
    return counts;
  }
  function makeCDF(pmf) {
    if (!pmf) return null;                          // null means exactly uniform
    var cdf = new Float64Array(pmf.length), s = 0;
    for (var i = 0; i < pmf.length; i++) { s += pmf[i]; cdf[i] = s; }
    cdf[cdf.length - 1] = 1;
    return cdf;
  }
  function sampleStratum(rng, K, cdf) {
    if (!cdf) return rng.int(K);
    var u = rng.u(), s = 0;
    while (s < K - 1 && u > cdf[s]) s++;
    return s;
  }

  /* ---------- one sequential trial under the paper's minimization rule ---------- */
  function trial(rng, n, p, L, cdf) {
    var K = Math.pow(L, p), i, j, s, toA;
    var mA = [], mB = [];
    for (j = 0; j < p; j++) { mA.push(new Int32Array(L)); mB.push(new Int32Array(L)); }
    var D = new Int32Array(K), z = new Int32Array(p);

    for (i = 0; i < n; i++) {
      s = sampleStratum(rng, K, cdf);
      var code = s;
      for (j = p - 1; j >= 0; j--) { z[j] = code % L; code = Math.floor(code / L); }
      var iA = 0, iB = 0;
      for (j = 0; j < p; j++) {
        var dA = mA[j][z[j]] + 1 - mB[j][z[j]];
        var dB = mA[j][z[j]] - mB[j][z[j]] - 1;
        iA += dA * dA;
        iB += dB * dB;
      }
      toA = iA < iB ? rng.u() < FAVOR : (iA > iB ? rng.u() < 1 - FAVOR : rng.u() < 0.5);
      if (toA) { for (j = 0; j < p; j++) mA[j][z[j]]++; D[s]++; }
      else     { for (j = 0; j < p; j++) mB[j][z[j]]++; D[s]--; }

    }
    return D;
  }

  /* ---------- covariance of D_n/sqrt(n) across replications ---------- */
  function covariance(rng, reps, n, p, L, pmf) {
    var K = Math.pow(L, p), rt = Math.sqrt(n), r, k, k2;
    var X = [], cdf = makeCDF(pmf);
    for (r = 0; r < reps; r++) {
      var D = trial(rng, n, p, L, cdf), row = new Float64Array(K);
      for (k = 0; k < K; k++) row[k] = D[k] / rt;
      X.push(row);
    }
    var mu = new Float64Array(K);
    for (r = 0; r < reps; r++) for (k = 0; k < K; k++) mu[k] += X[r][k] / reps;
    var S = [];
    for (k = 0; k < K; k++) S.push(new Float64Array(K));
    for (r = 0; r < reps; r++) {
      for (k = 0; k < K; k++) {
        var a = X[r][k] - mu[k];
        for (k2 = k; k2 < K; k2++) S[k][k2] += a * (X[r][k2] - mu[k2]) / (reps - 1);
      }
    }
    for (k = 0; k < K; k++) for (k2 = 0; k2 < k; k2++) S[k][k2] = S[k2][k];
    return S;
  }
  function quad(S, v) {                              // v' S v
    var t = 0, a, b, K = v.length;
    for (a = 0; a < K; a++) for (b = 0; b < K; b++) t += v[a] * S[a][b] * v[b];
    return t;
  }
  function diagQuad(pmf, v) {                        // v' diag(p) v
    var t = 0;
    for (var i = 0; i < v.length; i++) t += pmf[i] * v[i] * v[i];
    return t;
  }

  /* ---------- full run ---------- */
  function run(done) {
    var n = state.n, p = state.p, L = state.L, K = Math.pow(L, p);
    var rngT = new V.RNG(11071), rngO = new V.RNG(73013);
    var rngB = new V.RNG(90210), rngP = new V.RNG(4242);
    var p0 = new Float64Array(K);
    for (var z = 0; z < K; z++) p0[z] = 1 / K;
    var pHat = empiricalP(rngO, n, K);

    // Finite-n target under true p0, then the paper's plug-in bootstrap under pHat.
    setTimeout(function () {
      var Target = covariance(rngT, TARGET_REPS, n, p, L, null);
      setTimeout(function () {
        var Hat = covariance(rngB, BOOT, n, p, L, pHat);
        // Random unit-norm prognostic stratum-score patterns.
        var pats = [], i, k;
        for (i = 0; i < NPAT; i++) {
          var v = new Float64Array(K), nr = 0;
          for (k = 0; k < K; k++) { v[k] = rngP.norm(); nr += v[k] * v[k]; }
          nr = Math.sqrt(nr);
          for (k = 0; k < K; k++) v[k] /= nr;
          pats.push(v);
        }
        state.res = { Target: Target, Hat: Hat, p0: p0, pHat: pHat, pats: pats, K: K, n: n };
        done();
      }, 0);
    }, 0);
  }

  /* Two-sided rejection probability for U ~ N(mean, vTrue) when the test
     compares |U| with z_.975 * sqrt(vAssumed). At mean=0 this is test size. */
  function rejectionProbability(mean, vAssumed, vTrue) {
    var cutoff = 1.959964 * Math.sqrt(Math.max(vAssumed, 1e-12));
    var sd = Math.sqrt(Math.max(vTrue, 1e-12));
    return V.pnorm((-cutoff - mean) / sd) + 1 - V.pnorm((cutoff - mean) / sd);
  }

  /* ---------- drawing ---------- */
  function draw(W) {
    var H = 310, g = V.setupCanvas(cv, W, H), R = state.res;
    if (!R) { g.fillStyle = C.ink3; g.font = '12px ' + V.FONT; g.fillText('running…', 14, H / 2); return; }
    var i, j, k;

    /* ===== left: covariance heatmap ===== */
    var by = 36, bh = H - by - 54;
    var hmW = Math.min(bh - 26, Math.max(88, W * 0.24));
    var hx = 42, hy = by;
    V.title(g, hx, 12, 'Estimation error: estimate - target');
    var K = R.K, cell = hmW / K, mx = 0;
    for (i = 0; i < K; i++) for (j = 0; j < K; j++) {
      mx = Math.max(mx, Math.abs(R.Hat[i][j] - R.Target[i][j]));
    }
    if (!(mx > 0)) mx = 1;
    for (i = 0; i < K; i++) for (j = 0; j < K; j++) {
      var v = (R.Hat[i][j] - R.Target[i][j]) / mx, a = Math.min(1, Math.abs(v));
      g.fillStyle = v >= 0 ? 'rgba(122,36,48,' + (0.08 + 0.92 * a) + ')'
                           : 'rgba(156,111,31,' + (0.08 + 0.92 * a) + ')';
      g.fillRect(hx + j * cell, hy + i * cell, Math.ceil(cell), Math.ceil(cell));
    }
    g.strokeStyle = C.rule2; g.lineWidth = 1;
    g.strokeRect(hx + .5, hy + .5, hmW, hmW);
    g.fillStyle = C.ink3; g.font = '10px ' + V.FONT;
    g.fillText(K + ' strata', hx, hy + hmW + 13);
    g.fillStyle = 'rgba(122,36,48,.85)'; g.fillRect(hx + 46, hy + hmW + 8.5, 8, 8);
    g.fillStyle = C.ink3; g.fillText('over', hx + 58, hy + hmW + 13);
    g.fillStyle = 'rgba(156,111,31,.85)'; g.fillRect(hx + 84, hy + hmW + 8.5, 8, 8);
    g.fillStyle = C.ink3; g.fillText('under', hx + 96, hy + hmW + 13);
    g.fillText('max |difference|: ' + mx.toFixed(4), hx, hy + hmW + 27);

    /* ===== right: test size at effect 0, power otherwise ===== */
    var sx = hx + hmW + 54, sw = W - sx - 18;
    if (sw < 140) return;
    var isNull = Math.abs(state.effect) < 1e-12;
    V.title(g, sx, 12, (isNull ? 'Size' : 'Power') + ' of the nominal 5% test for survival analysis');
    var sbox = { x: sx + 34, y: by, w: sw - 44, h: bh };
    var ratesU = [], ratesA = [], psi = 1;
    var gamma2 = PROGNOSTIC_SCALE * PROGNOSTIC_SCALE;
    // Standard log-rank approximation: noncentrality ≈ sqrt(n) * |log(HR)| / 2.
    var meanShift = Math.sqrt(R.n) * Math.abs(state.effect) / 2;
    R.pats.forEach(function (v) {
      var vTrue = psi + gamma2 * quad(R.Target, v);
      var vUnadjusted = psi + gamma2 * diagQuad(R.p0, v);
      var vAdjusted = psi + gamma2 * quad(R.Hat, v);
      ratesU.push(rejectionProbability(meanShift, vUnadjusted, vTrue));
      ratesA.push(rejectionProbability(meanShift, vAdjusted, vTrue));
    });
    var maxRate = Math.max(Math.max.apply(null, ratesU), Math.max.apply(null, ratesA));
    var top = Math.min(1, Math.max(0.11, maxRate * 1.08));
    var SF = new V.Frame(g, sbox, [0, 1], [0, top]);
    SF.axes({ xticks: [], yfmt: function (v) { return (v * 100).toFixed(0) + '%'; } });
    // nominal level
    g.strokeStyle = C.warm; g.lineWidth = 1.25; g.setLineDash([4, 3]);
    g.beginPath(); g.moveTo(sbox.x, SF.py(0.05)); g.lineTo(sbox.x + sbox.w, SF.py(0.05)); g.stroke();
    g.setLineDash([]);
    g.fillStyle = C.warm; g.font = '10px ' + V.FONT;
    g.fillText(isNull ? '5% nominal' : '5% null benchmark', sbox.x + 4, SF.py(0.05) - 9);

    var colW = sbox.w / 2;
    [[ratesU, 'unadjusted robust test', C.accent, 0], [ratesA, 'adjusted test with bootstrap estimation of covariance', C.green, 1]].forEach(function (grp) {
      var arr = grp[0], cx = sbox.x + colW * (grp[3] + 0.5), jit = new V.RNG(99 + grp[3]);
      arr.forEach(function (s) {
        var x = cx + (jit.u() - 0.5) * colW * 0.66, y = SF.py(Math.min(s, top));
        g.beginPath(); g.arc(x, y, 3, 0, 6.2832);
        g.fillStyle = grp[2]; g.globalAlpha = .5; g.fill(); g.globalAlpha = 1;
        g.strokeStyle = grp[2]; g.lineWidth = .8; g.stroke();
      });
      g.fillStyle = C.ink2; g.font = '10.5px ' + V.FONT; g.textAlign = 'center';
      if (grp[3] === 1) {
        g.fillText('adjusted test with bootstrap', cx, sbox.y + sbox.h + 15);
        g.fillText('estimation of covariance', cx, sbox.y + sbox.h + 28);
      } else {
        g.fillText(grp[1], cx, sbox.y + sbox.h + 15);
      }
      g.textAlign = 'left';
    });
  }

  /* ---------- wiring ---------- */
  var redraw = V.responsive(cv, draw);
  var pending = false;
  function repaint() { draw(cv.parentElement.clientWidth); }
  function refresh() {
    if (state.busy) { pending = true; return; }
    state.busy = true;
    run(function () {
      state.busy = false;
      repaint();
      if (pending) { pending = false; refresh(); }
    });
  }

  V.slider(root, '#c-n', function (v) { state.n = v; refresh(); });
  V.slider(root, '#c-effect', function (v) { state.effect = v; repaint(); },
           function (v) { return v.toFixed(2); });
  V.seg(root, '#c-p', function (v) { state.p = +v; refresh(); });
  V.seg(root, '#c-L', function (v) { state.L = +v; refresh(); });

  refresh();
})();
