# Portfolio site

Static GitHub Pages site for Soumyadeep (MSc Bioinformatics, QMUL).
No frameworks, no build step, no tracking. Plain `index.html`, `styles.css`, `script.js`.

## Interactive elements

- **Lab 1 — Volcano explorer (HDACi RNA-seq):** canvas scatter with live
  significance / fold-change thresholds and a vorinostat–romidepsin switch.
  Point positions are simulated from the published summary counts; the two
  anchor genes (H1-0, CDKN1A) sit at their reported fold changes. A pipeline
  step explorer below the plot summarises the Snakemake workflow.
- **Lab 2 — QSAR model explorer (HIV-1 protease):** bars built from
  `classification_metrics_v3.csv` in the hiv_project repo, with metric
  (MCC / ROC-AUC / Brier) and validation scheme (nested CV / scaffold
  hold-out) switches. Clicking a model shows its full metric set.

## Publish

```bash
gh auth refresh -h github.com   # if the stored token is invalid
cd ~/claude/portfolio
git init && git add -A && git commit -m "Initial portfolio site"
gh repo create portfolio --public --source=. --push
gh api repos/soumyadeepreddu04-web/portfolio/pages -X POST -f source='{"branch":"main","path":"/"}'
```

Then open https://soumyadeepreddu04-web.github.io/portfolio/ (Pages can take a few minutes).

## Local preview

```bash
cd ~/claude/portfolio && python3 -m http.server 8000
```
