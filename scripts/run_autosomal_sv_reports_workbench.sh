#!/usr/bin/env bash
# Build the unified panel and refresh its cohort-wide analyses on all 22 autosomes.
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
export UNIFIED_ROOT="${UNIFIED_ROOT:-$HOME/unified_popped_lenient_p70}"
export POPPED_FULL_ROOT="${POPPED_FULL_ROOT:-$HOME/popped_full_same_original_pos_p70}"
export REPAIRED_ROOT="${REPAIRED_ROOT:-$HOME/popped_full_same_original_pos_p70_gt_union}"
export ASHG_ROOT="${ASHG_ROOT:-$HOME/ashg_revised}"
export LENIENT_RUN="${LENIENT_RUN:-$ASHG_ROOT/v3_lenient_recollapse_same_start_90_70}"
export JOBS="${JOBS:-4}" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg PYTHONUNBUFFERED=1
mkdir -p "$UNIFIED_ROOT"
exec 9>"$UNIFIED_ROOT/.autosomal_reports.lock"
flock -n 9 || { echo "Another autosomal report run holds the lock"; exit 1; }
exec > >(tee -a "$UNIFIED_ROOT/autosomal_reports.log") 2>&1
printf '%s commit=%s chromosomes=chr1-chr22 jobs=%s panel=%s popped=%s repaired=%s lenient=%s tracts=%s\n' \
    "$(date -u +%FT%TZ)" "$(git rev-parse HEAD)" "$JOBS" "$UNIFIED_ROOT" "$POPPED_FULL_ROOT" \
    "$REPAIRED_ROOT" "$LENIENT_RUN" "$ASHG_ROOT"
uv_bin=.tools/uv-bin/uv
if [[ ! -x "$uv_bin" ]]; then bash scripts/bootstrap_singleton_tools.sh; fi
run_script() {
    echo "$(date -u +%FT%TZ) $*"
    "$uv_bin" run --no-project --python 3.12 "$@"
}

bash scripts/run_unified_sv_panel_workbench.sh
run_script scripts/run_popped_full_batch.py --phase summary --root "$POPPED_FULL_ROOT" --jobs "$JOBS"
run_script scripts/summarize_popped_gt_union.py --original "$POPPED_FULL_ROOT" --repaired "$REPAIRED_ROOT" --jobs "$JOBS"
panel_args=(--panel "$UNIFIED_ROOT" --jobs "$JOBS")
tract_args=("${panel_args[@]}" --ashg "$ASHG_ROOT")
run_script scripts/median_sv_per_person.py "${panel_args[@]}"
run_script scripts/introgressed_sv_burden.py "${tract_args[@]}"
run_script scripts/introgressed_sv_burden.py "${tract_args[@]}" --simple-only
run_script scripts/introgressed_sv_segments.py "${tract_args[@]}"
bash scripts/run_introgressed_sv_allele_table_workbench.sh
run_script scripts/unified_sv_before_after.py "${tract_args[@]}" --popped "$POPPED_FULL_ROOT" --long "$LENIENT_RUN"
run_script scripts/audit_introgressed_long_tier.py "${tract_args[@]}" \
    --historical "$ASHG_ROOT/25_sv_segment_manhattan/sv_basepair_burden"
printf '\nAll 22 autosomes complete. SV allele counts by scope:\n'
cat "$UNIFIED_ROOT/introgressed_sv_segment_summary/ins_del_counts.tsv"
printf '\nHistorical versus current simple alleles found on at least one introgressed haplotype:\n'
cat "$UNIFIED_ROOT/long_tier_bp_audit/historical_simple_allele_counts.tsv"
