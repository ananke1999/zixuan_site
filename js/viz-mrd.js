/* ============================================================
   viz-mrd.js
   Paper 5 — Leveraging AI to evaluate MRD endpoint surrogacy in myeloma.

   Every number is the paper's own:
     Table 1 - the 20 two-arm comparisons from 19 randomized trials
               (MRD-CR rates, arm sizes, PFS hazard ratios)
     Table 3 - reported trial-level R^2 with 95% CIs, by disease population
               and by weighting scheme
     Table 4 - global odds ratios from the bivariate Plackett copula fitted to
               synthetic individual patient data

   Log odds ratios on the x axis are computed here from the rates in Table 1;
   the regression line is a weighted least-squares fit with sample-size weights.
   The R^2 values in the right-hand table are as reported in the paper.
   ============================================================ */
(function () {
  'use strict';
  var V = window.VZ, C = V.C;
  var root = document.getElementById('viz-mrd');
  if (!root) return;
  var cv = root.querySelector('canvas');

  /* trial, population, MRD-CR % (exp vs ctl), arm sizes, PFS HR, regimens */
  var TRIALS = [
    ['ATLAS','NDTE',53,31,93,87,0.51,'KRd vs R'],
    ['CASSIOPEIA','NDTE',34,20,543,542,0.47,'D-VTd vs VTd'],
    ['GEM2012MENOS65','NDTE',58,55,182,104,0.88,'VRD-BuMel vs VRD-Mel'],
    ['GRIFFIN','NDTE',62,27,104,103,0.45,'D-RVd vs RVd'],
    ['PERSEUS','NDTE',75,48,355,354,0.42,'D-VRd vs VRd'],
    ['TOURMALINE-MM3','NDTE',26,18,395,261,0.83,'Ixazomib vs placebo'],
    ['STaMINA (single auto)','NDTE',75,78,144,92,0.695,'Single Auto vs Auto+RVd'],
    ['STaMINA (tandem auto)','NDTE',85,78,55,92,0.985,'Tandem Auto vs Auto+RVd'],
    ['CLARION','NDTI',5,5,478,477,0.91,'KMP vs VMP'],
    ['TOURMALINE-MM2','NDTI',15,7,351,354,0.83,'Ixazomib vs placebo'],
    ['ALCYONE','NDTI',28,7,350,356,0.42,'D-VMP vs VMP'],
    ['MAIA','NDTI',31,10,368,369,0.53,'DRd vs Rd'],
    ['OCTANS','NDTI',30,7,146,74,0.43,'D-VMP vs VMP'],
    ['POLLUX','RRMM',33,7,286,283,0.44,'DRd vs Rd'],
    ['CASTOR','RRMM',15,2,251,247,0.31,'D-Vd vs Vd'],
    ['BOSTON','RRMM',5,4,195,207,0.70,'SVd vs Vd'],
    ['CANDOR','RRMM',22,8,312,154,0.64,'KdD vs Kd'],
    ['APOLLO','RRMM',9,2,151,153,0.63,'DaraPD vs PD'],
    ['IKEMA','RRMM',26,12,179,123,0.58,'Isa-Kd vs Kd'],
    ['CARTITUDE-4','RRMM',61,16,208,211,0.26,'Cilta-cel vs PVd/DPd']
  ].map(function (r) {
    var a = Math.max(r[2] / 100 * r[4], 0.5), b = Math.max(r[4] - a, 0.5);
    var c = Math.max(r[3] / 100 * r[5], 0.5), d = Math.max(r[5] - c, 0.5);
    return {
      name: r[0], pop: r[1], mrdT: r[2], mrdC: r[3], n: r[4] + r[5], hr: r[6], regimen: r[7],
      lor: Math.log((a / b) / (c / d)), lhr: Math.log(r[6])
    };
  });

  /* Table 3 — reported trial-level R^2 (weights = sample sizes | inverse variance) */
  var R2 = {
    PFS: [
      { pop: 'NDTE',  k: 8,  ss: '0.78', ci: '0.61–0.95', iv: '0.88' },
      { pop: 'NDTI',  k: 5,  ss: '0.85', ci: '0.74–0.97', iv: '0.84' },
      { pop: 'RRMM',  k: 7,  ss: '0.72', ci: '0.50–0.93', iv: '0.72' },
      { pop: 'All',   k: 20, ss: '0.71', ci: '0.52–0.89', iv: '0.78' }
    ],
    OS: [
      { pop: 'NDTE',  k: 5,  ss: '0.13', ci: '<0.01–0.41', iv: '0.31' },
      { pop: 'NDTI',  k: 4,  ss: '0.86', ci: '0.76–0.96',  iv: '0.85' },
      { pop: 'RRMM',  k: 7,  ss: '0.62', ci: '0.36–0.89',  iv: '0.64' },
      { pop: 'All',   k: 16, ss: '0.59', ci: '0.35–0.84',  iv: '0.61' }
    ]
  };

  /* Table 4 — global odds ratio, bivariate Plackett copula on synthetic IPD */
  var GOR = [
    { lab: 'All 7 studies',  n: 2728, est: 7.28, lo: 5.60, hi: 8.95 },
    { lab: 'NDTI + RRMM',    n: 2521, est: 7.58, lo: 5.80, hi: 9.37 },
    { lab: 'NDTI',           n: 1149, est: 6.37, lo: 4.32, hi: 8.41 },
    { lab: 'RRMM',           n: 1372, est: 9.21, lo: 6.01, hi: 12.42 }
  ];

  var POPCOL = { NDTE: C.accent, NDTI: C.warm, RRMM: C.green };
  var state = { pop: 'All', pts: [], frame: null };

  function subset() {
    return state.pop === 'All' ? TRIALS : TRIALS.filter(function (t) { return t.pop === state.pop; });
  }

  function draw(W) {
    var stacked = W < 560, H = stacked ? 700 : 400;
    var g = V.setupCanvas(cv, W, H), i;
    var gap = 26, leftW = stacked ? W : Math.max(230, (W - gap) * 0.585);
    var rightX = stacked ? 4 : leftW + gap, rightW = stacked ? W - 10 : W - rightX - 6;

    /* ===== scatter ===== */
    var box = { x: 46, y: 26, w: leftW - 58, h: stacked ? 260 : H - 96 };
    var sel = subset();
    var xlo = Math.min.apply(null, TRIALS.map(function (t) { return t.lor; })) - 0.18;
    var xhi = Math.max.apply(null, TRIALS.map(function (t) { return t.lor; })) + 0.18;
    var ylo = Math.min.apply(null, TRIALS.map(function (t) { return t.lhr; })) - 0.12;
    var yhi = Math.max.apply(null, TRIALS.map(function (t) { return t.lhr; })) + 0.12;
    var F = new V.Frame(g, box, [xlo, xhi], [ylo, yhi]);
    F.axes({
      xgrid: true,
      xlab: W > 700 ? 'treatment effect on MRD-negative complete response, log odds ratio'
                    : 'effect on MRD-negative CR, log odds ratio',
      ylab: W > 700 ? 'effect on progression-free survival, log HR' : 'effect on PFS, log HR'
    });
    V.title(g, box.x - 34, 11, W > 700 ? 'Trial-level surrogacy: 20 comparisons from 19 randomized trials'
                                       : 'Trial-level surrogacy');

    // no-effect reference lines
    g.strokeStyle = 'rgba(34,27,20,.22)'; g.lineWidth = 1; g.setLineDash([2, 3]);
    g.beginPath(); g.moveTo(F.px(0), box.y); g.lineTo(F.px(0), box.y + box.h); g.stroke();
    g.beginPath(); g.moveTo(box.x, F.py(0)); g.lineTo(box.x + box.w, F.py(0)); g.stroke();
    g.setLineDash([]);

    // weighted least-squares fit on the current selection
    var fit = null;
    if (sel.length >= 3) {
      fit = V.wls(sel.map(function (t) { return t.lor; }),
                  sel.map(function (t) { return t.lhr; }),
                  sel.map(function (t) { return t.n; }));
      g.strokeStyle = 'rgba(34,27,20,.6)'; g.lineWidth = 1.8;
      g.beginPath();
      g.moveTo(F.px(xlo), F.py(fit.b0 + fit.b1 * xlo));
      g.lineTo(F.px(xhi), F.py(fit.b0 + fit.b1 * xhi));
      g.stroke();
    }

    state.pts = [];
    var nmax = Math.max.apply(null, TRIALS.map(function (t) { return t.n; }));
    TRIALS.forEach(function (t) {
      var on = state.pop === 'All' || t.pop === state.pop;
      var x = F.px(t.lor), y = F.py(t.lhr);
      var rr = 4 + 9 * Math.sqrt(t.n / nmax);
      g.beginPath(); g.arc(x, y, rr, 0, 6.2832);
      g.fillStyle = POPCOL[t.pop];
      g.globalAlpha = on ? 0.34 : 0.07; g.fill();
      g.globalAlpha = on ? 1 : 0.16;
      g.strokeStyle = POPCOL[t.pop]; g.lineWidth = 1.6; g.stroke();
      g.globalAlpha = 1;
      if (on) state.pts.push({ x: x, y: y, r: rr + 3, t: t });
    });
    state.frame = F;

    g.fillStyle = C.ink3; g.font = '10px ' + V.FONT;
    g.fillText('bubble size scales with the number of patients', box.x, box.y + box.h + 42);

    /* ===== right column: reported R^2 ===== */
    var rightTop = stacked ? box.y + box.h + 62 : 0;
    if (stacked) {
      g.strokeStyle = C.rule; g.lineWidth = 1;
      g.beginPath(); g.moveTo(0, rightTop - 12.5); g.lineTo(W, rightTop - 12.5); g.stroke();
    }
    var ty = rightTop + 42;
    V.title(g, rightX, rightTop + 11, 'Reported trial-level R²');
    V.title(g, rightX, rightTop + 25, 'modelled against MRD negativity');
    g.font = '9.5px ' + V.FONT; g.fillStyle = C.ink3;
    var cP = rightX, cK = rightX + rightW * 0.30, cR = rightX + rightW * 0.46;
    g.fillText('population', cP, ty); g.fillText('k', cK, ty); g.fillText('R² (95% CI)', cR, ty);

    ['PFS', 'OS'].forEach(function (out, oi) {
      var y0 = ty + 16 + oi * 82;
      g.fillStyle = C.ink2; g.font = '600 10.5px ' + V.FONT;
      g.fillText(out === 'PFS' ? 'progression-free survival' : 'overall survival', cP, y0);
      R2[out].forEach(function (r, k) {
        var y = y0 + 15 + k * 14, hot = (r.pop === state.pop) || (state.pop === 'All' && r.pop === 'All');
        if (hot) {
          g.fillStyle = 'rgba(122,36,48,.09)';
          g.fillRect(cP - 4, y - 7, rightW + 4, 14);
        }
        g.font = (hot ? '600 ' : '') + '10.5px ' + V.FONT;
        g.fillStyle = hot ? C.accent : C.ink2; g.fillText(r.pop, cP, y);
        g.fillStyle = C.ink3; g.font = '10.5px ' + V.FONT;
        g.fillText(String(r.k), cK, y);
        g.fillStyle = hot ? C.accent : C.ink2; g.font = (hot ? '600 ' : '') + '10.5px ' + V.FONT;
        g.fillText(r.ss + '  (' + r.ci + ')', cR, y);
      });
    });

    /* ===== right column: copula global odds ratios ===== */
    var fy = ty + 176;
    g.strokeStyle = C.rule; g.lineWidth = 1;
    g.beginPath(); g.moveTo(rightX, fy - 14.5); g.lineTo(rightX + rightW, fy - 14.5); g.stroke();
    V.title(g, rightX, fy, 'Patient-level association, synthetic IPD');
    g.fillStyle = C.ink3; g.font = '9.5px ' + V.FONT;
    g.fillText('global odds ratio (95% CI), Plackett copula', rightX, fy + 13);

    var flo = 3, fhi = 13, fx = rightX + rightW * 0.42, fw = rightW - (fx - rightX) - 6;
    function fp(v) { return fx + (v - flo) / (fhi - flo) * fw; }
    g.strokeStyle = C.rule2; g.lineWidth = 1; g.setLineDash([2, 3]);
    [5, 10].forEach(function (v) {
      g.beginPath(); g.moveTo(fp(v), fy + 22); g.lineTo(fp(v), fy + 22 + GOR.length * 19); g.stroke();
    });
    g.setLineDash([]);
    g.fillStyle = C.ink3; g.font = '9.5px ' + V.FONT; g.textAlign = 'center';
    [5, 10].forEach(function (v) { g.fillText(String(v), fp(v), fy + 22 + GOR.length * 19 + 10); });
    g.textAlign = 'left';

    GOR.forEach(function (r, k) {
      var y = fy + 33 + k * 19;
      g.strokeStyle = C.accent; g.lineWidth = 1.4;
      g.beginPath(); g.moveTo(fp(r.lo), y); g.lineTo(fp(r.hi), y); g.stroke();
      [r.lo, r.hi].forEach(function (v) {
        g.beginPath(); g.moveTo(fp(v), y - 3.5); g.lineTo(fp(v), y + 3.5); g.stroke();
      });
      g.beginPath(); g.arc(fp(r.est), y, 4, 0, 6.2832); g.fillStyle = C.accent; g.fill();
      g.strokeStyle = '#fff'; g.lineWidth = 1.3; g.stroke();
      g.fillStyle = C.ink2; g.font = '10.5px ' + V.FONT;
      g.fillText(r.lab, rightX, y);
    });
  }

  /* ---------- hover ---------- */
  cv.addEventListener('mousemove', function (e) {
    var r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top, i;
    for (i = 0; i < state.pts.length; i++) {
      var p = state.pts[i];
      if ((x - p.x) * (x - p.x) + (y - p.y) * (y - p.y) < p.r * p.r) {
        var t = p.t;
        V.tip('<b>' + t.name + '</b>' + t.regimen + '<br>' + t.pop + ' · n = ' + t.n.toLocaleString() +
              '<br>MRD-CR ' + t.mrdT + '% vs ' + t.mrdC + '%<br>PFS HR ' + t.hr.toFixed(2),
              e.clientX, e.clientY);
        return;
      }
    }
    V.tip(null);
  });
  cv.addEventListener('mouseleave', function () { V.tip(null); });

  var redraw = V.responsive(cv, draw);
  V.seg(root, '#r-pop', function (v) { state.pop = v; draw(cv.parentElement.clientWidth); });
})();
