/* ============================================================
   common.js — shared canvas / RNG / stats helpers
   Classic script (no modules) so the site works from file://
   ============================================================ */
(function (global) {
  'use strict';

  /* ---------------- palette ---------------- */
  var C = {
    ink: '#221b14', ink2: '#5a4f42', ink3: '#7d7160',
    rule: '#e3d7c0', rule2: '#d0bfa0', panel: '#fbf8f1', sunken: '#f0e3cb',
    accent: '#7a2430', warm: '#9c6f1f', green: '#2f6b63', purple: '#6b4a6e',
    series: ['#7a2430', '#9c6f1f', '#2f6b63', '#6b4a6e', '#7d7160']
  };

  /* ---------------- RNG (seedable, mulberry32) ---------------- */
  function RNG(seed) {
    this.s = (seed >>> 0) || 12345;
    this.spare = null;
  }
  RNG.prototype.u = function () {
    this.s |= 0; this.s = (this.s + 0x6D2B79F5) | 0;
    var t = Math.imul(this.s ^ (this.s >>> 15), 1 | this.s);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  RNG.prototype.norm = function () {              // Marsaglia polar
    if (this.spare !== null) { var v = this.spare; this.spare = null; return v; }
    var a, b, s2;
    do { a = 2 * this.u() - 1; b = 2 * this.u() - 1; s2 = a * a + b * b; }
    while (s2 >= 1 || s2 === 0);
    var m = Math.sqrt(-2 * Math.log(s2) / s2);
    this.spare = b * m; return a * m;
  };
  RNG.prototype.exp = function (rate) { return -Math.log(1 - this.u()) / rate; };
  RNG.prototype.int = function (n) { return Math.floor(this.u() * n); };
  RNG.prototype.shuffle = function (arr) {
    for (var i = arr.length - 1; i > 0; i--) {
      var j = this.int(i + 1), t = arr[i]; arr[i] = arr[j]; arr[j] = t;
    }
    return arr;
  };

  /* ---------------- small stats ---------------- */
  function mean(a) { var s = 0, i; for (i = 0; i < a.length; i++) s += a[i]; return s / a.length; }
  function sd(a) {
    var m = mean(a), s = 0, i;
    for (i = 0; i < a.length; i++) s += (a[i] - m) * (a[i] - m);
    return Math.sqrt(s / Math.max(1, a.length - 1));
  }
  function quantile(sorted, p) {
    if (!sorted.length) return NaN;
    var h = (sorted.length - 1) * p, lo = Math.floor(h), hi = Math.ceil(h);
    return sorted[lo] + (h - lo) * (sorted[hi] - sorted[lo]);
  }
  // Standard normal quantile (Acklam's rational approximation, |err| < 1.15e-9)
  function qnorm(p) {
    if (p <= 0) return -Infinity; if (p >= 1) return Infinity;
    var a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
             1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00],
        b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
             6.680131188771972e+01, -1.328068155288572e+01],
        c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
             -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00],
        d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
             3.754408661907416e+00],
        pl = 0.02425, q, r;
    if (p < pl) {
      q = Math.sqrt(-2 * Math.log(p));
      return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) /
             ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
    }
    if (p > 1 - pl) {
      q = Math.sqrt(-2 * Math.log(1 - p));
      return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) /
              ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
    }
    q = p - 0.5; r = q * q;
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q /
           (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);
  }
  function pnorm(z) {                                   // Abramowitz–Stegun 7.1.26 on erf
    var s = z < 0 ? -1 : 1, x = Math.abs(z) / Math.SQRT2;
    var t = 1 / (1 + 0.3275911 * x);
    var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t
              + 0.254829592) * t * Math.exp(-x * x);
    return 0.5 * (1 + s * y);
  }

  /* weighted least squares of y on x; returns slope, intercept, weighted R^2 */
  function wls(x, y, w) {
    var sw = 0, i;
    for (i = 0; i < x.length; i++) sw += w[i];
    var mx = 0, my = 0;
    for (i = 0; i < x.length; i++) { mx += w[i] * x[i]; my += w[i] * y[i]; }
    mx /= sw; my /= sw;
    var sxx = 0, sxy = 0;
    for (i = 0; i < x.length; i++) { sxx += w[i] * (x[i]-mx) * (x[i]-mx); sxy += w[i] * (x[i]-mx) * (y[i]-my); }
    var b1 = sxy / sxx, b0 = my - b1 * mx, ssr = 0, sst = 0;
    for (i = 0; i < x.length; i++) {
      var e = y[i] - (b0 + b1 * x[i]);
      ssr += w[i] * e * e; sst += w[i] * (y[i]-my) * (y[i]-my);
    }
    return { b0: b0, b1: b1, r2: sst > 0 ? 1 - ssr / sst : NaN };
  }

  /* ---------------- canvas plumbing ---------------- */
  function setupCanvas(cv, cssW, cssH) {
    var dpr = Math.min(global.devicePixelRatio || 1, 2);
    cv.width = Math.round(cssW * dpr);
    cv.height = Math.round(cssH * dpr);
    cv.style.height = cssH + 'px';
    var g = cv.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.clearRect(0, 0, cssW, cssH);
    g.textBaseline = 'middle';
    return g;
  }
  /* Re-render on width change (ResizeObserver where available). */
  function responsive(cv, draw) {
    var last = -1;
    function tick() {
      var w = cv.parentElement.clientWidth - 0;
      if (w > 0 && Math.abs(w - last) > 0.5) { last = w; draw(w); }
    }
    if (global.ResizeObserver) {
      new ResizeObserver(tick).observe(cv.parentElement);
    } else {
      global.addEventListener('resize', tick);
    }
    tick();
    return tick;
  }

  /* Axis frame. box = {x,y,w,h} in css px; xd/yd are data domains [lo,hi]. */
  function Frame(g, box, xd, yd) {
    this.g = g; this.b = box; this.xd = xd; this.yd = yd;
  }
  Frame.prototype.px = function (v) {
    return this.b.x + (v - this.xd[0]) / (this.xd[1] - this.xd[0]) * this.b.w;
  };
  Frame.prototype.py = function (v) {
    return this.b.y + this.b.h - (v - this.yd[0]) / (this.yd[1] - this.yd[0]) * this.b.h;
  };
  Frame.prototype.inv = function (px, py) {
    return [this.xd[0] + (px - this.b.x) / this.b.w * (this.xd[1] - this.xd[0]),
            this.yd[0] + (this.b.y + this.b.h - py) / this.b.h * (this.yd[1] - this.yd[0])];
  };
  Frame.prototype.axes = function (opt) {
    opt = opt || {};
    var g = this.g, b = this.b, i, t, p;
    var xt = opt.xticks || niceTicks(this.xd[0], this.xd[1], 5);
    var yt = opt.yticks || niceTicks(this.yd[0], this.yd[1], 4);
    g.save();
    g.font = '10.5px ' + FONT;
    // grid
    g.strokeStyle = C.rule; g.lineWidth = 1;
    for (i = 0; i < yt.length; i++) {
      p = Math.round(this.py(yt[i])) + .5;
      if (p < b.y - 1 || p > b.y + b.h + 1) continue;
      g.beginPath(); g.moveTo(b.x, p); g.lineTo(b.x + b.w, p); g.stroke();
    }
    if (opt.xgrid) {
      for (i = 0; i < xt.length; i++) {
        p = Math.round(this.px(xt[i])) + .5;
        if (p < b.x - 1 || p > b.x + b.w + 1) continue;
        g.beginPath(); g.moveTo(p, b.y); g.lineTo(p, b.y + b.h); g.stroke();
      }
    }
    // frame line
    g.strokeStyle = C.rule2;
    g.beginPath(); g.moveTo(b.x, b.y + b.h + .5); g.lineTo(b.x + b.w, b.y + b.h + .5); g.stroke();
    // labels
    g.fillStyle = C.ink3; g.textAlign = 'center';
    for (i = 0; i < xt.length; i++) {
      p = this.px(xt[i]);
      if (p < b.x - 2 || p > b.x + b.w + 2) continue;
      t = opt.xfmt ? opt.xfmt(xt[i]) : fmt(xt[i]);
      g.fillText(t, p, b.y + b.h + 12);
    }
    g.textAlign = 'right';
    for (i = 0; i < yt.length; i++) {
      p = this.py(yt[i]);
      if (p < b.y - 2 || p > b.y + b.h + 2) continue;
      t = opt.yfmt ? opt.yfmt(yt[i]) : fmt(yt[i]);
      g.fillText(t, b.x - 7, p);
    }
    if (opt.xlab) {
      g.textAlign = 'center'; g.fillStyle = C.ink2; g.font = '11px ' + FONT;
      g.fillText(opt.xlab, b.x + b.w / 2, b.y + b.h + 28);
    }
    if (opt.ylab) {
      g.save(); g.translate(b.x - 34, b.y + b.h / 2); g.rotate(-Math.PI / 2);
      g.textAlign = 'center'; g.fillStyle = C.ink2; g.font = '11px ' + FONT;
      g.fillText(opt.ylab, 0, 0); g.restore();
    }
    g.restore();
  };

  var FONT = '"Work Sans",-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif';

  function niceTicks(lo, hi, n) {
    if (!(hi > lo)) return [lo];
    var span = hi - lo, step = Math.pow(10, Math.floor(Math.log(span / n) / Math.LN10));
    var err = span / n / step;
    if (err >= 7.5) step *= 10; else if (err >= 3.5) step *= 5; else if (err >= 1.5) step *= 2;
    var out = [], v = Math.ceil(lo / step) * step;
    for (; v <= hi + step * 1e-6; v += step) out.push(Math.abs(v) < step * 1e-6 ? 0 : v);
    return out;
  }
  function fmt(v) {
    var a = Math.abs(v);
    if (a === 0) return '0';
    if (a >= 1000) return (v / 1000) + 'k';
    if (a >= 10) return v.toFixed(0);
    if (a >= 1) return v.toFixed(1).replace(/\.0$/, '');
    if (a >= 0.01) return v.toFixed(2);
    return v.toPrecision(2);
  }

  function title(g, x, y, text, color) {
    g.save(); g.font = '600 11.5px ' + FONT; g.fillStyle = color || C.ink2;
    g.textAlign = 'left'; g.fillText(text, x, y); g.restore();
  }
  function roundRect(g, x, y, w, h, r) {
    r = Math.min(r, w / 2, h / 2);
    g.beginPath();
    g.moveTo(x + r, y); g.arcTo(x + w, y, x + w, y + h, r);
    g.arcTo(x + w, y + h, x, y + h, r); g.arcTo(x, y + h, x, y, r);
    g.arcTo(x, y, x + w, y, r); g.closePath();
  }
  /* kernel density on a grid, Gaussian kernel, Silverman bandwidth */
  function density(sample, grid) {
    var n = sample.length, s = sd(sample);
    var srt = sample.slice().sort(function (a, b) { return a - b; });
    var iqr = quantile(srt, .75) - quantile(srt, .25);
    var h = 0.9 * Math.min(s, iqr / 1.349 || s) * Math.pow(n, -0.2);
    if (!(h > 0)) h = 1e-6;
    var out = new Float64Array(grid.length), i, j, z;
    for (i = 0; i < grid.length; i++) {
      var acc = 0;
      for (j = 0; j < n; j++) { z = (grid[i] - sample[j]) / h; if (z > -5 && z < 5) acc += Math.exp(-.5 * z * z); }
      out[i] = acc / (n * h * 2.5066282746310002);
    }
    return out;
  }
  function linspace(a, b, n) {
    var out = new Float64Array(n), i;
    for (i = 0; i < n; i++) out[i] = a + (b - a) * i / (n - 1);
    return out;
  }

  /* ---------------- shared tooltip ---------------- */
  var tipEl = null;
  function tip(html, x, y) {
    if (!tipEl) { tipEl = document.createElement('div'); tipEl.className = 'tip'; document.body.appendChild(tipEl); }
    if (!html) { tipEl.classList.remove('on'); return; }
    tipEl.innerHTML = html; tipEl.classList.add('on');
    var r = tipEl.getBoundingClientRect();
    var left = Math.min(x + 14, global.innerWidth - r.width - 10);
    var top = y - r.height - 12; if (top < 8) top = y + 18;
    tipEl.style.left = left + 'px'; tipEl.style.top = top + 'px';
  }

  /* ---------------- control wiring ---------------- */
  function seg(root, sel, onPick) {                 // segmented button group
    var el = root.querySelector(sel);
    if (!el) {
      if (global.console && global.console.warn) global.console.warn('Visualization control not found: ' + sel);
      return function () { return undefined; };
    }
    el.addEventListener('click', function (e) {
      var b = e.target.closest('button'); if (!b) return;
      el.querySelectorAll('button').forEach(function (x) { x.setAttribute('aria-pressed', String(x === b)); });
      onPick(b.dataset.v, b);
    });
    return function () { return el.querySelector('[aria-pressed="true"]').dataset.v; };
  }
  function slider(root, sel, onInput, fmtv) {
    var el = root.querySelector(sel);
    var out = root.querySelector(sel + '-val');
    if (!el) {
      if (global.console && global.console.warn) global.console.warn('Visualization control not found: ' + sel);
      return function () { return NaN; };
    }
    function sync() { if (out) out.textContent = fmtv ? fmtv(+el.value) : el.value; }
    el.addEventListener('input', function () { sync(); onInput(+el.value); });
    sync();
    return function () { return +el.value; };
  }
  /* run a chunked loop without freezing the page */
  function chunked(total, chunk, step, done) {
    var i = 0;
    function go() {
      var end = Math.min(i + chunk, total);
      for (; i < end; i++) step(i);
      if (i < total) global.requestAnimationFrame(go); else done();
    }
    global.requestAnimationFrame(go);
  }

  global.VZ = {
    C: C, FONT: FONT, RNG: RNG,
    mean: mean, sd: sd, quantile: quantile, qnorm: qnorm, pnorm: pnorm, wls: wls,
    setupCanvas: setupCanvas, responsive: responsive, Frame: Frame, niceTicks: niceTicks,
    fmt: fmt, title: title, roundRect: roundRect, density: density, linspace: linspace,
    tip: tip, seg: seg, slider: slider, chunked: chunked
  };
})(window);
