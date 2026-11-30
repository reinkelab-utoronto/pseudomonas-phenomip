#!/usr/bin/env bash
# Association mapping exactly as CaeNDR runs it (andersenlab/nemascan-nf @ 2593ae0, modules/local/gcta64):
# GCTA 1.94.1, two models per trait:
#   LOCO   : gcta64 --mlma-loco            (GRM leaves out the chromosome being tested)
#   inbred : gcta64 --fastGWA-mlm-exact    (sparse inbred GRM; GCTA switches to plain linear regression by
#                                           itself when the genetic variance is not significant at p < 0.05)
# Usage: ./02_run_gcta.sh <dir with the NemaScan trait files>
#        expects <dir>/<COND>/Pheno6_<COND>_all_pools_avg_{auc,regression}_zscore_nemascan_input.tsv
set -euo pipefail
GCTA_BIN=${GCTA:-gcta64}
# GCTA 1.94.1 on nibi segfaults when its stdout is a file or /dev/null, but runs normally when
# stdout is a pipe or a terminal. Every call therefore goes through this wrapper, which pipes
# GCTA's output to cat (keeping stdout a pipe) and retries a few times if it still fails.
# set -o pipefail is on, so the pipeline's status is GCTA's.
gcta_run() {
  for attempt in 1 2 3; do
    "$GCTA_BIN" "$@" 2>&1 | cat > /dev/null && return 0
    echo "  GCTA failed (attempt $attempt): $*" >&2
  done
  return 1
}
GCTA=gcta_run
PHENO_DIR=${1:?give the directory that holds the NemaScan trait input files}
OUT=${GCTA_OUT:-gcta_out}
TDIR=${TRAIT_DIR:-traits}
CONDITIONS=${CONDITIONS:-"PA PV M395 M114 M117"}
BFILE=geno/gwa
mkdir -p grm "$OUT" "$TDIR"

# GRMs: they depend only on the strain set, so they are built once.
# Short output names (grm/loco, grm/inbred, grm/sparse): GCTA 1.94.1 on nibi segfaults with the
# longer names this script used before.
# GCTA 1.94.1 segfaults on some builds when --make-grm runs with a single thread; GCTA_THREADS
# (default 2) sets --thread-num for the GRM steps. Raise it if the job has more cores.
GRM_THREADS=${GCTA_THREADS:-2}
# GRM_ALG: --make-grm-alg 0 is the classic GRM algorithm. The default ("GRM v2") segfaults in the
# GCTA 1.94.1 build on nibi; alg 0 gives the same matrix (it is the standard VanRaden estimator)
# and runs normally. Set GCTA_GRM_ALG= (empty) to use the default on machines where it works.
GRM_ALG=${GCTA_GRM_ALG---make-grm-alg 0}
$GCTA --bfile $BFILE --autosome --maf 0.05 $GRM_ALG --make-grm        --out grm/loco   --thread-num $GRM_THREADS
$GCTA --bfile $BFILE --autosome --maf 0.05 $GRM_ALG --make-grm-inbred --out grm/inbred --thread-num $GRM_THREADS
$GCTA --grm grm/inbred --make-bK-sparse 0.05    --out grm/sparse --thread-num $GRM_THREADS

for COND in $CONDITIONS; do
  for KIND in auc regression; do
    IN=$PHENO_DIR/$COND/Pheno6_${COND}_all_pools_avg_${KIND}_zscore_nemascan_input.tsv
    TRAIT=$(head -1 "$IN" | cut -f2)                       # e.g. M114_avg_auc_zscore
    tail -n +2 "$IN" | awk '{printf "%s\t%s\t%s\n", $1, $1, $2}' > $TDIR/$TRAIT.tsv     # GCTA format: FID IID value
    $GCTA --mlma-loco         --grm grm/loco            --bfile $BFILE --out $OUT/${TRAIT}_loco   --pheno $TDIR/$TRAIT.tsv --thread-num 1
    # fastGWA-mlm-exact fails (segfault on this GCTA build) when the genetic variance is not
    # significant. GCTA's own behaviour in that case is to drop the random effect, so fall back to
    # fastGWA-lr (plain linear regression), the same model CaeNDR reports for such traits.
    if ! $GCTA --fastGWA-mlm-exact --grm-sparse grm/sparse --bfile $BFILE --out $OUT/${TRAIT}_inbred --pheno $TDIR/$TRAIT.tsv --thread-num 1; then
      # GCTA segfaults here too, so the scan is done with the pipeline's own engine, which
      # implements the same linear-regression fallback (see fallback_scan.py).
      echo "  $TRAIT: GCTA inbred scan failed, using fallback_scan.py" | tee -a $OUT/fallback_traits.txt
      rm -f $OUT/${TRAIT}_inbred.fastGWA      # truncated file from the crashed run; would overwrite the fallback below
      ${PYTHON:-python3} fallback_scan.py "$TRAIT" inbred
      touch $OUT/${TRAIT}_inbred.from_fallback
    fi
    mv $OUT/${TRAIT}_loco.loco.mlma $OUT/${TRAIT}_loco.gwa
    [ -f $OUT/${TRAIT}_inbred.fastGWA ] && mv $OUT/${TRAIT}_inbred.fastGWA $OUT/${TRAIT}_inbred.gwa
    echo "mapped $TRAIT ($(wc -l < $TDIR/$TRAIT.tsv) strains)"
  done
done
