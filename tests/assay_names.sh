#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# Gate for input.rna_assay / input.atac_assay: step 01 reads the assays it is
# told to, and refuses names the object does not have.
#
#   tests/assay_names.sh [path/to/scenicplus_01_seurat_to_anndata.R]
#
# Needs Rscript with Seurat, Matrix and optparse on PATH. Builds a small made-up
# object and runs the REAL script on it, three cases at a time because each one
# loads Seurat. The optional argument runs the suite against another copy of the
# script, which is how the suite itself gets checked: a broken copy must fail.
# -----------------------------------------------------------------------------
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRIPT="$(realpath "${1:-$ROOT/scripts/scenicplus_01_seurat_to_anndata.R}")"
command -v Rscript >/dev/null || { echo "Rscript not on PATH"; exit 1; }
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"

FAIL=0
say() { printf '  %-4s %s\n' "$1" "$2"; [[ "$1" == FAIL ]] && FAIL=1; return 0; }

# The same data twice, under the usual assay names and under others. RNA and
# ATAC values differ, so reading the wrong assay cannot pass unnoticed.
cat > make.R <<'EOF'
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
set.seed(1)
cells <- paste0("cell", 1:40)
counts <- function(rows, lambda)
  as(matrix(rpois(length(rows) * 40, lambda), length(rows), 40,
            dimnames = list(rows, cells)), "CsparseMatrix")
rna  <- counts(paste0("Gene", 1:30), 3)
atac <- counts(sprintf("chr1-%d-%d", 1:25 * 1000, 1:25 * 1000 + 500), 1)
umap <- matrix(rnorm(80), 40, 2, dimnames = list(cells, c("umap_1", "umap_2")))
make <- function(rna_name, atac_name, file) {
  obj <- CreateSeuratObject(rna, assay = rna_name, project = "p")
  obj <- NormalizeData(obj, verbose = FALSE)
  obj[[atac_name]] <- CreateAssayObject(counts = atac)
  # Named alike in both objects: the metadata's nCount_<assay> columns follow
  # the assay names, and are not what this test is about.
  obj@meta.data <- data.frame(cell_type = rep(c("A", "B"), 20), row.names = cells)
  obj[["umap"]] <- CreateDimReducObject(umap, key = "umap_", assay = rna_name)
  saveRDS(obj, file)
}
make("RNA", "peaks", "usual.rds")
make("GEX", "ATAC",  "renamed.rds")
EOF
Rscript make.R >make.log 2>&1 || { cat make.log; echo "could not build the test objects"; exit 1; }

run() {   # run <case> <object> [flags...]
    local name="$1" rds="$2"; shift 2
    Rscript "$SCRIPT" --rds "$rds" --celltype_col cell_type --reduction umap \
        --out_dir "$name" "$@" >"$name.log" 2>&1
    echo $? >"$name.rc"
}
run usual     usual.rds &
run empty     usual.rds   --rna_assay '' --atac_assay '' &
run renamed   renamed.rds --rna_assay GEX --atac_assay ATAC &
wait
run noflags   renamed.rds &
run wrongatac usual.rds   --atac_assay ATAC &
run same      usual.rds   --rna_assay peaks &
wait

passed()  { [[ "$(cat "$1.rc")" == 0 ]]; }
refused() { [[ "$(cat "$1.rc")" != 0 && -z "$(ls -A "$1" 2>/dev/null)" ]]; }
says()    { grep -qF -- "$2" "$1.log"; }

# Without this, two empty directories would count as identical below.
if passed usual && [[ -s usual/atac_counts.mtx && -s usual/rna_norm.mtx ]] \
   && [[ "$(wc -l <usual/atac_regions.tsv)" == 25 && "$(wc -l <usual/rna_features.tsv)" == 30 ]]; then
    say ok "RNA and peaks are read when no name is given"
else say FAIL "the usual names no longer work"; tail -5 usual.log; fi

if passed empty && diff -r usual empty >/dev/null; then
    say ok "empty names mean the same thing"
else say FAIL "empty names differ from no names"; tail -5 empty.log; fi

if passed renamed && diff -r usual renamed >/dev/null; then
    say ok "the same data under other names gives identical files"
else say FAIL "renamed assays give different files"; tail -5 renamed.log; fi

if refused noflags && says noflags "input.rna_assay 'RNA', input.atac_assay 'peaks'" \
   && says noflags "Available: GEX, ATAC"; then
    say ok "missing assays are refused: both keys named, the real names listed"
else say FAIL "missing assays are not refused properly"; tail -5 noflags.log; fi

if refused wrongatac && says wrongatac "input.atac_assay 'ATAC'" \
   && ! says wrongatac "input.rna_assay"; then
    say ok "one wrong name is refused, and only that key is named"
else say FAIL "a wrong ATAC name is not refused properly"; tail -5 wrongatac.log; fi

if refused same && says same "both name 'peaks'"; then
    say ok "one assay for both modalities is refused"
else say FAIL "one assay for both modalities is not refused"; tail -5 same.log; fi

echo
[[ $FAIL -eq 0 ]] && echo "all checks passed" || echo "FAILED"
exit $FAIL
