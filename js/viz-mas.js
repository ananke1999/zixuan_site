/* ============================================================
   viz-mas.js
   Paper 4 — Systematic literature reviews with two multi-agentic systems.

   All numbers below are the paper's own, transcribed from
     Table 3 : 30-run Monte Carlo screening on the NSCLC benchmark (n = 2,236)
     Table 4 : extraction accuracy by confidence level
     Figure 4: screening pipeline for the network-meta-analysis reproduction
   Nothing here is simulated.
   ============================================================ */
(function () {
  'use strict';
  var V = window.VZ, C = V.C;
  var root = document.getElementById('viz-mas');
  if (!root) return;
  var cv = root.querySelector('canvas');

  /* ---------- Table 3 ---------- */
  var METRICS = [
    { k: 'sens', lab: 'Sensitivity', hint: 'share of truly eligible trials that were caught' },
    { k: 'ppv',  lab: 'Precision',   hint: 'share of flagged trials that were genuinely eligible' },
    { k: 'f1',   lab: 'F1',          hint: 'harmonic mean of sensitivity and precision' },
    { k: 'acc',  lab: 'Accuracy',    hint: 'share of all 2,236 trials classified correctly' },
    { k: 'spec', lab: 'Specificity', hint: 'share of ineligible trials correctly rejected' },
    { k: 'wss',  lab: 'Work saved',  hint: 'work saved over sampling at fixed recall' }
  ];
  var VARIANTS = [
    { k: 'single', lab: 'single LLM',  col: '#ab9c85', shape: 'circle' },
    { k: 'agA',    lab: 'agentic, non-consensus resolved automatically', col: C.warm, shape: 'square' },
    { k: 'agB',    lab: 'agentic, non-consensus resolved by human', col: C.accent, shape: 'triangle' }
  ];
  var MODELS = [
    { k: 'DS',   lab: 'Deepseek v4 pro',
      single: { acc:.960, sens:.583, spec:1.000, ppv:.997, f1:.736, mcc:.746, wss:.528, hum:150.3, tok:4.1 },
      agA:    { acc:.975, sens:.790, spec:.995,  ppv:.941, f1:.859, mcc:.849, wss:.710, hum:12.67, tok:17.7 },
      agB:    { acc:.992, sens:.926, spec:.999,  ppv:.987, f1:.955, mcc:.951, wss:.837, hum:150,   tok:17.7 } },
    { k: 'GemF', lab: 'Gemini 3.5 flash',
      single: { acc:.969, sens:.991, spec:.967, ppv:.755, f1:.857, mcc:.850, wss:.866, hum:0,  tok:4.3 },
      agA:    { acc:.970, sens:.988, spec:.968, ppv:.762, f1:.861, mcc:.863, wss:.865, hum:0,  tok:22.8 },
      agB:    { acc:.973, sens:.995, spec:.971, ppv:.780, f1:.874, mcc:.867, wss:.874, hum:44, tok:22.8 } },
    { k: 'Hope', lab: 'HopeAI Gemma 4 (internally built)',
      single: { acc:.966, sens:.941, spec:.968, ppv:.755, f1:.839, mcc:.826, wss:.825, hum:0,  tok:3.8 },
      agA:    { acc:.967, sens:.941, spec:.974, ppv:.765, f1:.844, mcc:.831, wss:.824, hum:0,  tok:20.3 },
      agB:    { acc:.973, sens:.974, spec:.971, ppv:.796, f1:.869, mcc:.859, wss:.844, hum:25, tok:20.3 } }
  ];

  /* ---------- Figure 4: the network-meta-analysis reproduction ---------- */
  var FLOW = {
    screened: 1784,
    consensus: 1684, yes: 14, no: 1670,
    nonconsensus: 100, eligible: 24, ineligible: 76,
    yesInOriginal: 12, yesNew: 2,
    eligInOriginal: 9, eligNew: 15,
    recovered: 1, notRetrievable: 7, extraTotal: 17, originalTrials: 29
  };

  var state = { metric: 'sens', hot: null };
  var hitboxes = [];

  function marker(g, x, y, variant, radius) {
    g.beginPath();
    if (variant.shape === 'square') {
      g.rect(x - radius, y - radius, radius * 2, radius * 2);
    } else if (variant.shape === 'triangle') {
      g.moveTo(x, y - radius - 1);
      g.lineTo(x + radius + 1, y + radius);
      g.lineTo(x - radius - 1, y + radius);
      g.closePath();
    } else {
      g.arc(x, y, radius, 0, 6.2832);
    }
    g.fillStyle = variant.col; g.fill();
    g.strokeStyle = '#fff'; g.lineWidth = 1.3; g.stroke();
  }

  function draw(W) {
    var narrow = W < 520, chartY = narrow ? 82 : 58, chartH = 132;
    var fy = chartY + chartH + 30, flowRows = narrow ? 2 : 1;
    var resultY = fy + 16 + flowRows * 58 + (flowRows - 1) * 10 + 16;
    var H = resultY + (narrow ? 38 : 22);
    var g = V.setupCanvas(cv, W, H);
    hitboxes = [];
    var m = state.metric, i;

    /* ===== top: dumbbell chart of Table 3 ===== */
    var labelW = narrow ? Math.min(142, W * 0.34) : Math.min(176, W * 0.30);
    var box = { x: labelW + 10, y: chartY, w: W - labelW - 76, h: chartH }; // right margin holds deltas
    var F = new V.Frame(g, box, [0, 1], [0, 1]);
    F.axes({ yticks: [], xgrid: true, xfmt: function (v) { return v.toFixed(2); } });
    var met = METRICS.filter(function (x) { return x.k === m; })[0];
    var chartTitle = met.lab + ' on the NSCLC (n=2236) benchmark';
    V.title(g, 14, 11, chartTitle);

    /* Legend is kept with the chart title, outside the data region. */
    g.font = '9.5px ' + V.FONT; g.textAlign = 'left';
    var titleWidth = g.measureText(chartTitle).width;
    var legendX = narrow ? 14 : Math.max(14 + titleWidth + 18, W - 288);
    var legendY = narrow ? 34 : 11;
    VARIANTS.forEach(function (v, k) {
      var y = legendY + k * 15;
      marker(g, legendX + 4, y, v, 3.8);
      g.fillStyle = C.ink2; g.fillText(v.lab, legendX + 13, y);
    });

    var rowH = box.h / MODELS.length;
    MODELS.forEach(function (mo, r) {
      var yc = box.y + rowH * r + rowH / 2;
      var xs = VARIANTS.map(function (v) { return F.px(mo[v.k][m]); });
      g.strokeStyle = C.rule2; g.lineWidth = 2.5;
      g.beginPath(); g.moveTo(Math.min.apply(null, xs), yc); g.lineTo(Math.max.apply(null, xs), yc); g.stroke();
      VARIANTS.forEach(function (v, k) {
        var x = xs[k];
        marker(g, x, yc, v, 5.5);
        hitboxes.push({ x: x, y: yc, r: 9, html: '<b>' + mo.lab + ' · ' + v.lab + '</b>' +
          met.lab + ': ' + mo[v.k][m].toFixed(3) + '<br>human reviews: ' + mo[v.k].hum +
          '<br>tokens: ' + mo[v.k].tok + 'm' });
      });
      g.fillStyle = C.ink2; g.font = '600 10.5px ' + V.FONT; g.textAlign = 'right';
      var words = mo.lab.split(' '), lines = [''];
      words.forEach(function (word) {
        var test = lines[lines.length - 1] ? lines[lines.length - 1] + ' ' + word : word;
        if (g.measureText(test).width <= labelW - 8 || lines.length === 2) lines[lines.length - 1] = test;
        else lines.push(word);
      });
      var labelY = yc - (lines.length - 1) * 6;
      lines.forEach(function (line, li) { g.fillText(line, box.x - 10, labelY + li * 12); });
      g.textAlign = 'left';
      var d = mo.agB[m] - mo.single[m];
      g.fillStyle = d > 0.001 ? C.green : C.ink3; g.font = '10.5px ' + V.FONT;
      g.fillText((d >= 0 ? '+' : '') + d.toFixed(3), Math.max.apply(null, xs) + 12, yc);
    });
    /* ===== bottom: the network-meta-analysis reproduction ===== */
    g.strokeStyle = C.rule; g.lineWidth = 1;
    g.beginPath(); g.moveTo(0, fy - 12.5); g.lineTo(W, fy - 12.5); g.stroke();
    if (narrow) {
      g.fillStyle = C.ink2; g.font = '600 10.5px ' + V.FONT;
      g.fillText('Network meta-analysis: first-line metastatic colorectal cancer', 4, fy + 2);
    } else {
      V.title(g, 4, fy + 2, 'Reproducing a published network meta-analysis of first-line metastatic colorectal cancer');
    }

    var cols = narrow ? 2 : 4, pad = 10, cw = (W - pad * (cols - 1)) / cols, ch = 58;
    var stages = [
      { t: 'screened', n: FLOW.screened, sub: 'ClinicalTrials.gov records',
        tip: 'The published review’s own selection criteria, pasted in unchanged as the query.' },
      { t: 'consensus', n: FLOW.consensus, sub: FLOW.yes + ' eligible · ' + FLOW.no.toLocaleString() + ' rejected',
        tip: 'All agents agreed. Finalized without human input. ' + FLOW.yesInOriginal +
             ' of the ' + FLOW.yes + ' appear in the original review; ' + FLOW.yesNew + ' are new.' },
      { t: 'sent to human review', n: FLOW.nonconsensus, sub: 'agents disagreed',
        tip: 'Disagreement is the trigger for human involvement — the humans only ever see ' +
             FLOW.nonconsensus + ' of ' + FLOW.screened.toLocaleString() + ' records.' },
      { t: 'confirmed eligible', n: FLOW.eligible, sub: FLOW.eligInOriginal + ' in original · ' + FLOW.eligNew + ' new',
        tip: 'Two human reviewers adjudicated. ' + FLOW.eligNew + ' of these were missed by the original manual review.' }
    ];
    stages.forEach(function (s, k) {
      var row = Math.floor(k / cols), col = k % cols;
      var x = col * (cw + pad), y = fy + 16 + row * (ch + 10);
      g.fillStyle = k === 3 ? 'rgba(122,36,48,.07)' : C.sunken;
      V.roundRect(g, x, y, cw, ch, 3); g.fill();
      g.strokeStyle = k === 3 ? 'rgba(122,36,48,.35)' : C.rule; g.lineWidth = 1;
      V.roundRect(g, x + .5, y + .5, cw - 1, ch - 1, 3); g.stroke();
      g.fillStyle = k === 3 ? C.accent : C.ink;
      g.font = '600 19px ' + V.FONT;
      g.fillText(s.n.toLocaleString(), x + 11, y + 20);
      g.fillStyle = C.ink2; g.font = '11px ' + V.FONT;
      g.fillText(s.t, x + 11, y + 37);
      g.fillStyle = C.ink3; g.font = '10.5px ' + V.FONT;
      g.fillText(s.sub, x + 11, y + 50);
      hitboxes.push({ rect: [x, y, cw, ch], html: '<b>' + s.n.toLocaleString() + ' ' + s.t + '</b>' + s.tip });
      if (col < cols - 1) {
        g.strokeStyle = C.rule2; g.lineWidth = 1.4;
        g.beginPath(); g.moveTo(x + cw + 1, y + ch / 2); g.lineTo(x + cw + pad - 1, y + ch / 2); g.stroke();
      }
    });
    var ny = resultY;
    g.fillStyle = C.ink2; g.font = '11.5px ' + V.FONT;
    if (narrow) {
      g.fillText('Net result: ' + FLOW.extraTotal + ' additional eligible studies beyond the', 4, ny);
      g.fillText(FLOW.originalTrials + ' in the original review, changing the clinical conclusion.', 4, ny + 15);
    } else {
      g.fillText('Net result: ' + FLOW.extraTotal + ' additional eligible studies beyond the ' +
                 FLOW.originalTrials + ' in the original review, changing the clinical conclusion.', 4, ny);
    }
  }

  /* ---------- hover ---------- */
  cv.addEventListener('mousemove', function (e) {
    var r = cv.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top, i;
    for (i = 0; i < hitboxes.length; i++) {
      var h = hitboxes[i];
      if (h.r) { if ((x - h.x) * (x - h.x) + (y - h.y) * (y - h.y) < h.r * h.r) { V.tip(h.html, e.clientX, e.clientY); return; } }
      else if (x >= h.rect[0] && x <= h.rect[0] + h.rect[2] && y >= h.rect[1] && y <= h.rect[1] + h.rect[3]) {
        V.tip(h.html, e.clientX, e.clientY); return;
      }
    }
    V.tip(null);
  });
  cv.addEventListener('mouseleave', function () { V.tip(null); });

  var redraw = V.responsive(cv, draw);
  V.seg(root, '#m-metric', function (v) { state.metric = v; draw(cv.parentElement.clientWidth); });
})();
