#!/bin/bash
# Copy one comparison's kept outputs off scrubbed (dereferencing the
# symlinks published into --outdir) into the study's data directory in this
# checkout, under the names the other methylation studies commit, plus the
# run's trace into run/pipeline_info/. Run from the repository root.
#
#   harvest.sh <outdir> <comparison_id>
#
# Fails if any required file is missing, so a purge or a failed comparison
# is noticed at once rather than at commit time.
set -euo pipefail
OUT="${1:?outdir}"; CMP="${2:?comparison_id}"
STUDY=VENKATARAMAN2024_OA_WGBS
M="$OUT/methylation"; P="${STUDY}_${CMP}"
DEST="data/studies/$STUDY"
mkdir -p "$DEST/run/pipeline_info/$CMP"

# Per-CpG sensitivity runs (comparisons_cpg.tsv): the full per-CpG table is
# millions of rows, so keep only the CpGs passing the paper's thresholds
# (q <= 0.01 and |difference| >= 50) plus the QC tables and manifest, under
# cpg_methylkit/.
if [[ "$CMP" == *_cpg_methylkit ]]; then
  D="$DEST/cpg_methylkit"; mkdir -p "$D"
  python3 - "$M/standardized/${P}_dmr_standardized.tsv" "$D/${P}_dmls.tsv" "$D/${P}_summary.tsv" <<'PY'
import csv, sys
src, dml_path, sum_path = sys.argv[1:4]
n = n_q = n_dml = hyper = hypo = 0
with open(src) as fh, open(dml_path, "w", newline="") as out:
    r = csv.DictReader(fh, delimiter="\t")
    w = csv.DictWriter(out, fieldnames=r.fieldnames, delimiter="\t")
    w.writeheader()
    for row in r:
        n += 1
        try:
            q = float(row["qvalue"]); d = float(row["meth_diff_percent"])
        except ValueError:
            continue
        if q <= 0.01:
            n_q += 1
            if abs(d) >= 50:
                n_dml += 1; w.writerow(row)
                hyper += d > 0; hypo += d < 0
with open(sum_path, "w") as fh:
    fh.write("n_cpgs_tested\tn_q_le_0.01\tn_dml_q_le_0.01_diff_ge_50\tn_hyper\tn_hypo\n")
    fh.write(f"{n}\t{n_q}\t{n_dml}\t{hyper}\t{hypo}\n")
print(f"{src}: {n} CpGs, {n_q} at q <= 0.01, {n_dml} DMLs (|diff| >= 50)")
PY
  gzip -f -n "$D/${P}_dmls.tsv"
  cp -L "$M/standardized/${P}_standardize_qc.tsv" "$D/"
  cp -L "$M/dmr/${P}_methylkit_qc.tsv"            "$D/${P}_dmr_qc.tsv"
  cp -L "$M/annotated/${P}_annotation_qc.tsv"     "$D/"
  cp -L "$M/manifest/${P}_manifest.json"          "$D/${P}_workflow_manifest.json"
  cp -L "$OUT/pipeline_info_${CMP}"/* "$DEST/run/pipeline_info/$CMP/" 2>/dev/null || true
  echo "harvested $CMP -> $D"
  exit 0
fi

cp -L "$M/standardized/${P}_dmr_standardized.tsv" "$DEST/${P}_dmr_standardized.tsv"
gzip -f -n "$DEST/${P}_dmr_standardized.tsv"
cp -L "$M/standardized/${P}_standardize_qc.tsv"   "$DEST/${P}_standardize_qc.tsv"
cp -L "$M/manifest/${P}_manifest.json"            "$DEST/${P}_workflow_manifest.json"
cp -L "$M/report/${P}_report.html"                "$DEST/${P}_methylation_report.html"
cp -L "$M/dmr/${P}_methylkit_qc.tsv"              "$DEST/${P}_dmr_qc.tsv"
cp -L "$M/annotated/${P}_annotation_qc.tsv"       "$DEST/${P}_annotation_qc.tsv"
cp -L "$M/manifest/versions.yml"                  "$DEST/run/pipeline_info/$CMP/versions.yml"
cp -L "$OUT/pipeline_info_${CMP}"/* "$DEST/run/pipeline_info/$CMP/" 2>/dev/null || true
echo "harvested $CMP -> $DEST"
