"use strict";

/* ---------- seeded RNG (mulberry32) + gaussian ---------- */
function mulberry32(seed) {
  return function () {
    seed |= 0; seed = (seed + 0x6D2B79F5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const rng = mulberry32(20261221);
let spare = null;
function gauss() {
  if (spare !== null) { const v = spare; spare = null; return v; }
  let u = 0, v = 0, s = 0;
  do { u = rng() * 2 - 1; v = rng() * 2 - 1; s = u * u + v * v; } while (s >= 1 || s === 0);
  const m = Math.sqrt(-2 * Math.log(s) / s);
  spare = v * m; return u * m;
}

/* ---------- segmented controls ---------- */
function wireSeg(container, attr, onChange) {
  const buttons = container.querySelectorAll("button");
  buttons.forEach((btn) => {
    btn.addEventListener("click", () => {
      buttons.forEach((b) => { b.classList.remove("active"); b.setAttribute("aria-pressed", "false"); });
      btn.classList.add("active");
      btn.setAttribute("aria-pressed", "true");
      onChange(btn.dataset[attr]);
    });
  });
}

/* ---------- Lab 1: volcano ---------- */
const N = 3000;
const genes = [];
for (let i = 0; i < N; i++) {
  const e = rng() < 0.55 ? gauss() * 0.35 : gauss() * 1.6;
  const fcV = e + gauss() * 0.35;
  const fcR = 1.39 * e + gauss() * 0.85;
  genes.push({
    id: i + 1,
    name: null,
    vorinostat: { fc: fcV, nl: Math.max(0.12, Math.min(8.2, 0.35 + 2.1 * Math.abs(fcV) + gauss() * 0.55)) },
    romidepsin: { fc: fcR, nl: Math.max(0.12, Math.min(8.2, 0.35 + 2.1 * Math.abs(fcR) + gauss() * 0.55)) }
  });
}
genes[0] = { id: 0, name: "H1-0", vorinostat: { fc: 4.46, nl: 7.6 }, romidepsin: { fc: 6.15, nl: 7.9 } };
genes[1] = { id: 0, name: "CDKN1A", vorinostat: { fc: 1.58, nl: 6.4 }, romidepsin: { fc: 1.58, nl: 6.6 } };

const volcanoState = { drug: "vorinostat", pThresh: 1.3, fcThresh: 1.0 };
const canvas = document.getElementById("volcano");
const ctx = canvas.getContext("2d");
const tip = document.getElementById("volcano-tip");
const X_MIN = -4.5, X_MAX = 6.5, Y_MAX = 8.5;
const PAD = { l: 56, r: 16, t: 14, b: 40 };

function cssVar(name) { return getComputedStyle(document.documentElement).getPropertyValue(name).trim(); }
function toXY(fc, nl, w, h) {
  const pw = w - PAD.l - PAD.r, ph = h - PAD.t - PAD.b;
  return [PAD.l + ((fc - X_MIN) / (X_MAX - X_MIN)) * pw, PAD.t + ph - (nl / Y_MAX) * ph];
}

function drawVolcano() {
  const dpr = window.devicePixelRatio || 1;
  const w = canvas.clientWidth, h = canvas.clientHeight;
  if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
  }
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  const pw = w - PAD.l - PAD.r, ph = h - PAD.t - PAD.b;
  ctx.font = "11px " + cssVar("--mono");
  ctx.textBaseline = "middle";

  ctx.strokeStyle = cssVar("--line"); ctx.fillStyle = cssVar("--muted"); ctx.lineWidth = 1;
  for (let x = -4; x <= 6; x += 2) {
    const [px] = toXY(x, 0, w, h);
    ctx.beginPath(); ctx.moveTo(px, PAD.t); ctx.lineTo(px, PAD.t + ph); ctx.stroke();
    ctx.textAlign = "center"; ctx.fillText(String(x), px, PAD.t + ph + 16);
  }
  for (let y = 0; y <= 8; y += 2) {
    const [, py] = toXY(0, y, w, h);
    ctx.beginPath(); ctx.moveTo(PAD.l, py); ctx.lineTo(PAD.l + pw, py); ctx.stroke();
    ctx.textAlign = "right"; ctx.fillText(String(y), PAD.l - 10, py);
  }
  ctx.textAlign = "center"; ctx.fillText("log₂ fold change", PAD.l + pw / 2, h - 8);
  ctx.save(); ctx.translate(14, PAD.t + ph / 2); ctx.rotate(-Math.PI / 2);
  ctx.fillText("−log₁₀ p", 0, 0); ctx.restore();

  ctx.strokeStyle = cssVar("--amber"); ctx.setLineDash([5, 4]); ctx.lineWidth = 1.2;
  const [lx1] = toXY(-volcanoState.fcThresh, 0, w, h);
  const [lx2] = toXY(volcanoState.fcThresh, 0, w, h);
  const [, ly] = toXY(0, volcanoState.pThresh, w, h);
  ctx.beginPath(); ctx.moveTo(lx1, PAD.t); ctx.lineTo(lx1, PAD.t + ph); ctx.stroke();
  ctx.beginPath(); ctx.moveTo(lx2, PAD.t); ctx.lineTo(lx2, PAD.t + ph); ctx.stroke();
  ctx.beginPath(); ctx.moveTo(PAD.l, ly); ctx.lineTo(PAD.l + pw, ly); ctx.stroke();
  ctx.setLineDash([]);

  let up = 0, down = 0, ns = 0;
  for (const g of genes) {
    const d = g[volcanoState.drug];
    const sig = d.nl >= volcanoState.pThresh && Math.abs(d.fc) >= volcanoState.fcThresh;
    const [px, py] = toXY(d.fc, d.nl, w, h);
    ctx.beginPath();
    if (g.name) {
      ctx.arc(px, py, 6, 0, Math.PI * 2);
      ctx.strokeStyle = cssVar("--amber"); ctx.lineWidth = 2; ctx.stroke();
      ctx.fillStyle = cssVar("--amber");
      ctx.textAlign = "left";
      ctx.fillText(g.name, px + 10, py);
    } else {
      ctx.arc(px, py, 2.2, 0, Math.PI * 2);
      ctx.fillStyle = !sig ? "#5b6b7a" : (d.fc > 0 ? cssVar("--teal") : cssVar("--red"));
      ctx.fill();
    }
    if (sig) { if (d.fc > 0) up++; else down++; } else ns++;
  }
  document.getElementById("st-up").textContent = up.toLocaleString("en-GB");
  document.getElementById("st-down").textContent = down.toLocaleString("en-GB");
  document.getElementById("st-ns").textContent = ns.toLocaleString("en-GB");
}

canvas.addEventListener("mousemove", (ev) => {
  const rect = canvas.getBoundingClientRect();
  const mx = ev.clientX - rect.left, my = ev.clientY - rect.top;
  let best = null, bestDist = 100;
  for (const g of genes) {
    const d = g[volcanoState.drug];
    const [px, py] = toXY(d.fc, d.nl, canvas.clientWidth, canvas.clientHeight);
    const dist = (px - mx) ** 2 + (py - my) ** 2;
    if (dist < bestDist) { bestDist = dist; best = { g, d }; }
  }
  if (!best) { tip.hidden = true; return; }
  tip.hidden = false;
  tip.textContent = (best.g.name || ("gene #" + best.g.id)) +
    " · log₂FC " + best.d.fc.toFixed(2) + " · −log₁₀p " + best.d.nl.toFixed(1);
  tip.style.left = Math.min(mx + 12, rect.width - 190) + "px";
  tip.style.top = Math.max(my - 34, 4) + "px";
});
canvas.addEventListener("mouseleave", () => { tip.hidden = true; });

wireSeg(document.querySelector("#lab-rnaseq .lab-head .seg"), "drug", (d) => {
  volcanoState.drug = d; drawVolcano();
});
document.getElementById("p-thresh").addEventListener("input", (ev) => {
  volcanoState.pThresh = parseFloat(ev.target.value);
  document.getElementById("p-out").textContent = "−log₁₀ p ≥ " + volcanoState.pThresh.toFixed(2);
  drawVolcano();
});
document.getElementById("fc-thresh").addEventListener("input", (ev) => {
  volcanoState.fcThresh = parseFloat(ev.target.value);
  document.getElementById("fc-out").textContent = "|log₂FC| ≥ " + volcanoState.fcThresh.toFixed(1);
  drawVolcano();
});

/* ---------- Lab 1b: pipeline steps ---------- */
const pipeline = [
  ["fetch_fastq", "curl", "Streams each library from ENA (PRJNA472973) and keeps the first 20 million read pairs — about a quarter of each library, with the cost measured against full-depth counts."],
  ["trim", "fastp", "Adapter and quality trimming, with a per-library QC report."],
  ["align", "Subread", "Aligns read pairs to GRCh38 plus the 92 ERCC spike-in sequences. Only uniquely mapped pairs are kept."],
  ["count", "featureCounts", "Read pairs per gene under GENCODE v50, reverse-stranded, merged into one count matrix for all 12 libraries."],
  ["deseq2", "DESeq2 + ashr", "Paired model ~ donor + treatment, so each donor is their own control. Shrunken fold changes for ranking; Wald tests for significance at 5% FDR."],
  ["gsea", "fgsea", "Hallmark gene-set enrichment on the full ranked list — no fold-change cut-off to argue about."],
  ["ercc", "DESeq2", "Spike-in check: known ratios (−2, +0.58, +1 on the log₂ scale) are recovered almost exactly, testing the normalisation assumption."],
  ["compare_published", "DESeq2", "Same model fitted to the authors' deposited counts. Fold changes correlate at r = 0.97–0.98 across 15,535 genes."],
  ["loo", "DESeq2", "Refit without each donor in turn. Fold changes barely move (r ≥ 0.98) and no gene changes direction."],
  ["report", "Typst", "Figures, a single JSON file holding every headline number, and the PDF write-up."]
];
const stepsEl = document.getElementById("pipe-steps");
const detailEl = document.getElementById("pipe-detail");
pipeline.forEach(([name, tool, text], i) => {
  const btn = document.createElement("button");
  btn.type = "button";
  btn.textContent = name;
  btn.addEventListener("click", () => {
    stepsEl.querySelectorAll("button").forEach((b) => b.classList.remove("active"));
    btn.classList.add("active");
    detailEl.innerHTML = "<strong>" + name + "</strong> · " + tool + " — " + text;
  });
  stepsEl.appendChild(btn);
  if (i === 0) btn.click();
});

/* ---------- Lab 2: QSAR explorer ---------- */
const models = [
  { name: "Extra Trees + SMOTE", note: "champion", champion: true,
    nested:  { mcc: 0.584, roc: 0.920, brier: 0.053, acc: 0.916, prec: 0.960, rec: 0.947, f1: 0.953, thr: 0.691 },
    holdout: { mcc: 0.574, roc: 0.883, brier: 0.058, acc: 0.930, prec: 0.943, rec: 0.981, f1: 0.962, thr: 0.500 } },
  { name: "Gradient Boosting", note: "",
    nested:  { mcc: 0.572, roc: 0.907, brier: 0.056, acc: 0.924, prec: 0.953, rec: 0.963, f1: 0.958, thr: 0.586 },
    holdout: { mcc: 0.541, roc: 0.909, brier: 0.055, acc: 0.913, prec: 0.953, rec: 0.949, f1: 0.951, thr: 0.721 } },
  { name: "Logistic Regression", note: "baseline",
    nested:  { mcc: 0.456, roc: 0.860, brier: 0.069, acc: 0.885, prec: 0.951, rec: 0.920, f1: 0.935, thr: 0.798 },
    holdout: { mcc: 0.504, roc: 0.858, brier: 0.067, acc: 0.909, prec: 0.947, rec: 0.952, f1: 0.949, thr: 0.727 } },
  { name: "Random Forest", note: "",
    nested:  { mcc: 0.369, roc: 0.857, brier: 0.073, acc: 0.804, prec: 0.955, rec: 0.821, f1: 0.880, thr: 0.789 },
    holdout: { mcc: 0.424, roc: 0.869, brier: 0.073, acc: 0.823, prec: 0.966, rec: 0.831, f1: 0.893, thr: 0.806 } },
  { name: "Linear SVC", note: "",
    nested:  { mcc: 0.347, roc: 0.793, brier: 0.078, acc: 0.841, prec: 0.944, rec: 0.875, f1: 0.908, thr: 0.864 },
    holdout: { mcc: 0.376, roc: 0.821, brier: 0.073, acc: 0.901, prec: 0.925, rec: 0.968, f1: 0.946, thr: 0.500 } },
  { name: "Extra Trees", note: "no SMOTE",
    nested:  { mcc: 0.343, roc: 0.805, brier: 0.077, acc: 0.838, prec: 0.932, rec: 0.885, f1: 0.902, thr: 0.767 },
    holdout: { mcc: 0.578, roc: 0.873, brier: 0.063, acc: 0.932, prec: 0.939, rec: 0.989, f1: 0.963, thr: 0.710 } },
  { name: "Dummy Prior", note: "predicts all active", baseline: true,
    nested:  { mcc: 0.000, roc: 0.500, brier: 0.093, acc: 0.896, prec: 0.896, rec: 1.000, f1: 0.945, thr: 0.897 },
    holdout: { mcc: 0.000, roc: 0.500, brier: 0.094, acc: 0.105, prec: 0.000, rec: 0.000, f1: 0.000, thr: 0.897 } }
];

const qsarState = { metric: "mcc", view: "nested", selected: "Extra Trees + SMOTE" };
const barsEl = document.getElementById("qsar-bars");
const qsarDetail = document.getElementById("qsar-detail");
const metricLabels = { mcc: "MCC", roc: "ROC-AUC", brier: "Brier score" };

function barWidth(metric, value) {
  if (metric === "brier") return Math.min(100, (value / 0.10) * 100);
  return value * 100;
}

function renderQsar() {
  const sorted = models.slice().sort((a, b) => {
    const av = a[qsarState.view][qsarState.metric], bv = b[qsarState.view][qsarState.metric];
    return qsarState.metric === "brier" ? av - bv : bv - av;
  });
  barsEl.innerHTML = "";
  for (const m of sorted) {
    const v = m[qsarState.view][qsarState.metric];
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "bar-row" + (m.champion ? " champion" : "") + (m.baseline ? " baseline" : "") +
      (m.name === qsarState.selected ? " selected" : "");
    btn.setAttribute("aria-pressed", m.name === qsarState.selected ? "true" : "false");
    btn.innerHTML =
      '<span class="name">' + m.name + (m.note ? "<small>" + m.note + "</small>" : "") + "</span>" +
      '<span class="bar-track"><span class="bar-fill" style="width:' + barWidth(qsarState.metric, v).toFixed(1) + '%"></span></span>' +
      '<span class="bar-val">' + v.toFixed(3) + "</span>";
    btn.addEventListener("click", () => { qsarState.selected = m.name; renderQsar(); });
    barsEl.appendChild(btn);
  }
  const m = models.find((x) => x.name === qsarState.selected);
  const d = m[qsarState.view];
  const label = qsarState.view === "nested" ? "Nested CV (3,246 molecules)" : "Scaffold hold-out (812 molecules)";
  qsarDetail.innerHTML =
    "<p><strong>" + m.name + "</strong> — " + label + " · metric shown: " + metricLabels[qsarState.metric] + "</p>" +
    "<dl>" +
    "<div><dt>MCC</dt><dd>" + d.mcc.toFixed(3) + "</dd></div>" +
    "<div><dt>ROC-AUC</dt><dd>" + d.roc.toFixed(3) + "</dd></div>" +
    "<div><dt>Brier</dt><dd>" + d.brier.toFixed(3) + "</dd></div>" +
    "<div><dt>Accuracy</dt><dd>" + d.acc.toFixed(3) + "</dd></div>" +
    "<div><dt>Precision</dt><dd>" + d.prec.toFixed(3) + "</dd></div>" +
    "<div><dt>Recall</dt><dd>" + d.rec.toFixed(3) + "</dd></div>" +
    "<div><dt>F1</dt><dd>" + d.f1.toFixed(3) + "</dd></div>" +
    "<div><dt>Threshold</dt><dd>" + d.thr.toFixed(3) + "</dd></div>" +
    "</dl>";
}

wireSeg(document.querySelector('[data-metric]')?.parentElement, "metric", (v) => {
  qsarState.metric = v; renderQsar();
});
wireSeg(document.querySelector('[data-view]')?.parentElement, "view", (v) => {
  qsarState.view = v; renderQsar();
});
renderQsar();

/* ---------- initial draw + resize ---------- */
new ResizeObserver(() => drawVolcano()).observe(canvas);
drawVolcano();
