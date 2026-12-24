"use strict";

const byId = (id) => document.getElementById(id);
const thousands = (n) => n.toLocaleString("en-GB");
const minus = (text) => text.replace("-", "−");

const PAD = { left: 52, right: 10, top: 12, bottom: 44 };
const X = { min: -7, max: 9, ticks: [-6, -4, -2, 0, 2, 4, 6, 8] };
const Y_TICKS = [0, 5, 20, 50, 100, 150];
const P_CAP = 150;
const HOVER_RADIUS = 16;
const UP = "#c8322f";
const DOWN = "#2a6fc4";
const NOT_CALLED = "#c4c4c4";
const INK = "#1a1a1a";
const MUTED = "#555";

const { names } = GENES;
const upperNames = names.map((name) => name.toUpperCase());
const every = names.map((_, i) => i);
const xs = new Float32Array(names.length);
const ys = new Float32Array(names.length);
const canvas = byId("volcano");
const ctx = canvas.getContext("2d");
const tip = document.querySelector(".tip");
let selected = names.indexOf("H1-0");

for (const drug of ["vorinostat", "romidepsin"]) {
  // null marks a p-value that underflowed to zero, so it must sort above every other gene.
  GENES[drug].nlp = GENES[drug].nlp.map((value) => value ?? Infinity);
}

function fillTable(table, headings, rows) {
  table.replaceChildren(table.createTHead(), table.createTBody());
  const addRow = (section, cells, isHeading) => {
    const row = section.insertRow();
    cells.forEach((text, column) => {
      const cell = document.createElement(isHeading || column === 0 ? "th" : "td");
      cell.textContent = text;
      row.append(cell);
    });
  };
  addRow(table.tHead, headings, true);
  rows.forEach((cells) => addRow(table.tBodies[0], cells, false));
}

function foldText(lfc) {
  return `${(2 ** Math.abs(lfc)).toFixed(1)}-fold ${lfc > 0 ? "up" : "down"}`;
}

function pText(nlp) {
  if (nlp === Infinity) return "below 1e−300";
  const p = 10 ** -nlp;
  return p < 0.001 ? minus(p.toExponential(1)) : p.toFixed(3);
}

function drawVolcano() {
  const data = GENES[byId("drug").value];
  const cutoff = -Math.log10(Number(byId("fdr").value));
  const minimum = Math.log2(Number(byId("fold").value));
  const groups = { [NOT_CALLED]: [], [DOWN]: [], [UP]: [] };
  for (const i of every) {
    const called = data.nlp[i] > cutoff && Math.abs(data.shrunk[i]) >= minimum;
    groups[!called ? NOT_CALLED : data.lfc[i] > 0 ? UP : DOWN].push(i);
  }

  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  const right = width - PAD.right;
  const bottom = height - PAD.bottom;
  const px = (v) => PAD.left + ((v - X.min) / (X.max - X.min)) * (right - PAD.left);
  const py = (v) => bottom - Math.sqrt(v / P_CAP) * (bottom - PAD.top);
  canvas.width = Math.round(width * devicePixelRatio);
  canvas.height = Math.round(height * devicePixelRatio);
  ctx.scale(devicePixelRatio, devicePixelRatio);
  ctx.font = `14px ${getComputedStyle(document.body).fontFamily}`;
  ctx.textBaseline = "middle";

  ctx.strokeStyle = INK;
  ctx.fillStyle = MUTED;
  ctx.beginPath();
  ctx.moveTo(PAD.left, PAD.top);
  ctx.lineTo(PAD.left, bottom);
  ctx.lineTo(right, bottom);
  ctx.textAlign = "center";
  for (const tick of X.ticks) {
    ctx.moveTo(px(tick), bottom);
    ctx.lineTo(px(tick), bottom + 4);
    ctx.fillText(minus(String(tick)), px(tick), bottom + 14);
  }
  ctx.fillText("log2 fold change", (PAD.left + right) / 2, height - 9);
  ctx.textAlign = "right";
  for (const tick of Y_TICKS) {
    ctx.moveTo(PAD.left - 4, py(tick));
    ctx.lineTo(PAD.left, py(tick));
    ctx.fillText(tick, PAD.left - 8, py(tick));
  }
  ctx.stroke();
  ctx.save();
  ctx.translate(9, (PAD.top + bottom) / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.textAlign = "center";
  ctx.fillText("−log10 adjusted p", 0, 0);
  ctx.restore();

  for (const [fill, members] of Object.entries(groups)) {
    ctx.fillStyle = fill;
    ctx.beginPath();
    for (const i of members) {
      xs[i] = px(data.shrunk[i]);
      ys[i] = py(Math.min(data.nlp[i], P_CAP));
      ctx.moveTo(xs[i] + 1.6, ys[i]);
      ctx.arc(xs[i], ys[i], 1.6, 0, Math.PI * 2);
    }
    ctx.fill();
  }

  ctx.beginPath();
  ctx.arc(xs[selected], ys[selected], 5, 0, Math.PI * 2);
  ctx.lineWidth = 2;
  ctx.stroke();
  const flip = xs[selected] + 14 + ctx.measureText(names[selected]).width > width;
  const labelX = xs[selected] + (flip ? -10 : 10);
  ctx.textAlign = flip ? "right" : "left";
  ctx.lineWidth = 4;
  ctx.strokeStyle = "#fff";
  ctx.strokeText(names[selected], labelX, ys[selected]);
  ctx.fillStyle = INK;
  ctx.fillText(names[selected], labelX, ys[selected]);

  byId("counts").textContent = `${thousands(groups[UP].length)} genes up (red), ` +
    `${thousands(groups[DOWN].length)} down (blue), ${thousands(groups[NOT_CALLED].length)} not called (grey).`;
  const strongest = [...groups[UP], ...groups[DOWN]]
    .sort((a, b) => data.nlp[b] - data.nlp[a] || Math.abs(data.lfc[b]) - Math.abs(data.lfc[a]))
    .slice(0, 20);
  fillTable(byId("gene-table"), ["gene", "change", "log2 fold change", "adjusted p"],
    strongest.map((i) => [names[i], foldText(data.lfc[i]), minus(data.lfc[i].toFixed(2)), pText(data.nlp[i])]));
}

function select(i) {
  selected = i;
  const { vorinostat, romidepsin } = GENES;
  byId("gene-result").textContent = `${names[i]}: ${foldText(vorinostat.lfc[i])} with vorinostat ` +
    `(adjusted p ${pText(vorinostat.nlp[i])}), ${foldText(romidepsin.lfc[i])} with romidepsin ` +
    `(adjusted p ${pText(romidepsin.nlp[i])}).`;
  drawVolcano();
}

function nearest(event) {
  const box = canvas.getBoundingClientRect();
  let best = -1;
  let bestDistance = HOVER_RADIUS ** 2;
  for (const i of every) {
    const distance = (xs[i] - event.clientX + box.left) ** 2 + (ys[i] - event.clientY + box.top) ** 2;
    if (distance < bestDistance) {
      bestDistance = distance;
      best = i;
    }
  }
  return best;
}

canvas.addEventListener("pointermove", (event) => {
  const i = nearest(event);
  tip.hidden = i < 0;
  if (i < 0) return;
  tip.textContent = `${names[i]}, ${foldText(GENES[byId("drug").value].lfc[i])}`;
  tip.style.left = `${Math.max(0, Math.min(xs[i] + 10, canvas.clientWidth - tip.offsetWidth))}px`;
  tip.style.top = `${Math.max(0, ys[i] - tip.offsetHeight - 8)}px`;
});
canvas.addEventListener("pointerleave", () => { tip.hidden = true; });
canvas.addEventListener("click", (event) => {
  const i = nearest(event);
  if (i < 0) return;
  byId("gene").value = names[i];
  select(i);
});

byId("controls").addEventListener("submit", (event) => event.preventDefault());
byId("controls").addEventListener("change", drawVolcano);
byId("gene").addEventListener("input", () => {
  const query = byId("gene").value.trim();
  const match = upperNames.indexOf(query.toUpperCase());
  if (match >= 0) select(match);
  else if (query) byId("gene-result").textContent = `No gene called ${query} among the ${thousands(names.length)} tested.`;
});

fillTable(byId("model-table"), ["model", "MCC, cross-validation", "MCC, hold-out", "accuracy, cross-validation"],
  MODELS.map(({ model, nested, sd, holdout }) => [
    model,
    `${nested.mcc.toFixed(3)} ± ${sd.mcc.toFixed(3)}`,
    holdout.mcc.toFixed(3),
    nested.accuracy.toFixed(3),
  ]));
select(selected);
new ResizeObserver(drawVolcano).observe(canvas);
