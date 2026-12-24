import csv
import gzip
import json
import math
from pathlib import Path

SITE = Path(__file__).resolve().parent
RNASEQ_DE = SITE.parent / "hdaci-rnaseq" / "results" / "de"
QSAR_METRICS = SITE.parent / "hiv_project" / "classification_metrics_v3.csv"

CONTRASTS = {"vorinostat": "SAHA_vs_DMSO", "romidepsin": "RMD_vs_DMSO"}
FDR_CHOICES = [0.1, 0.05, 0.01, 0.001]
METRICS = ["mcc", "roc_auc", "accuracy", "brier", "precision", "recall", "f1", "threshold"]


def read_contrast(contrast):
    with gzip.open(RNASEQ_DE / f"{contrast}.csv.gz", "rt", newline="") as handle:
        return {row["gene_id"]: row for row in csv.DictReader(handle)}


def neg_log10(padj):
    # DESeq2 reports 0 when a p-value underflows; null keeps that distinct from a real value.
    if padj == 0:
        return None
    value = -math.log10(padj)
    # Extra digits near the FDR cut-offs so that rounding never moves a gene across one.
    return round(value, 5 if value < 4 else 3)


def count_calls(drug, fdr, min_abs_shrunk):
    cutoff = -math.log10(fdr)
    called = [
        lfc
        for lfc, shrunk, nlp in zip(drug["lfc"], drug["shrunk"], drug["nlp"])
        if (nlp is None or nlp > cutoff) and abs(shrunk) >= min_abs_shrunk
    ]
    up = sum(lfc > 0 for lfc in called)
    return up, len(called) - up


def check_rounding(drug, rows):
    for fdr in FDR_CHOICES:
        up, down = count_calls(drug, fdr, 0)
        called = sum(float(row["padj"]) < fdr for row in rows)
        if up + down != called:
            raise ValueError(f"rounding changed the calls at FDR {fdr}: {up + down} vs {called}")


def build_genes():
    summary = json.loads((RNASEQ_DE / "de_summary.json").read_text())
    tables = {drug: read_contrast(contrast) for drug, contrast in CONTRASTS.items()}
    gene_ids = list(tables["vorinostat"])
    if set(gene_ids) != set(tables["romidepsin"]) or len(gene_ids) != summary["genes_tested"]:
        raise ValueError("the two contrasts do not cover the same tested genes")

    genes = {"names": [tables["vorinostat"][gene_id]["gene_name"] for gene_id in gene_ids]}
    for drug, contrast in CONTRASTS.items():
        rows = [tables[drug][gene_id] for gene_id in gene_ids]
        genes[drug] = {
            "lfc": [round(float(row["log2FoldChange"]), 5) for row in rows],
            "shrunk": [round(float(row["log2FoldChange_shrunk"]), 4) for row in rows],
            "nlp": [neg_log10(float(row["padj"])) for row in rows],
        }
        check_rounding(genes[drug], rows)
        expected = summary["contrasts"][contrast]
        alpha = summary["alpha"]
        calls = count_calls(genes[drug], alpha, 0)
        calls += count_calls(genes[drug], alpha, summary["lfc_strong"])
        published = tuple(expected[key] for key in ("up", "down", "up_strong", "down_strong"))
        if calls != published:
            raise ValueError(f"{drug}: calls {calls} differ from de_summary.json {published}")
    return genes


def build_qsar():
    with QSAR_METRICS.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    holdout = {row["model"]: row for row in rows if row["stage"] == "external_validation"}
    return [
        {
            "model": row["model"],
            "champion": row["champion_model"] == "True",
            "nested": {m: round(float(row[f"{m}_mean"]), 6) for m in METRICS},
            "sd": {m: round(float(row[f"{m}_std"]), 6) for m in METRICS},
            "holdout": {m: round(float(holdout[row["model"]][m]), 6) for m in METRICS},
        }
        for row in rows
        if row["stage"] == "nested_cv_summary"
    ]


# A script rather than JSON, so the page also works when index.html is opened straight from disk.
output = SITE / "data.js"
output.write_text(
    "".join(
        f"const {name} = {json.dumps(content, separators=(',', ':'))};\n"
        for name, content in (("GENES", build_genes()), ("MODELS", build_qsar()))
    )
)
print(f"{output.name}: {output.stat().st_size:,} bytes")
