#!/usr/bin/env bash
set -euo pipefail
umask 077
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo"

version=0.11.16
uv_bin=""
for candidate in "$repo/.tools/uv-bin/uv" "$(command -v uv || true)"; do
    if [[ -x "$candidate" && "$("$candidate" --version | awk '{print $2}')" == "$version" ]]; then
        uv_bin="$candidate"
        break
    fi
done
if [[ -z "$uv_bin" ]]; then
    mkdir -p "$repo/.tools/uv-bin"
    installer="$(mktemp "$repo/.tools/install-uv.XXXXXX")"
    trap 'rm -f "$installer"' EXIT
    curl --fail --location --silent --show-error --retry 3 \
        "https://releases.astral.sh/github/uv/releases/download/$version/uv-installer.sh" -o "$installer"
    UV_UNMANAGED_INSTALL="$repo/.tools/uv-bin" sh "$installer"
    rm -f "$installer"
    trap - EXIT
    uv_bin="$repo/.tools/uv-bin/uv"
    [[ "$("$uv_bin" --version | awk '{print $2}')" == "$version" ]]
fi
printf 'Using %s (%s)\n' "$("$uv_bin" --version)" "$uv_bin"
export MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export LD_LIBRARY_PATH="$repo/.native/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
if [[ ${1:-} == --merged ]]; then
    shift
    output="$HOME/gamma_smc_plots/tmrca_lt4500_10kb_10k_pairs_truvari"
    panel=(--merged-panel --populations EUR --sv-panel "${UNIFIED_ROOT:-$HOME/unified_popped_lenient_p70}")
    use_cache=true
    for arg in "$@"; do
        case "$arg" in
            --sv-af-histogram|--cluster-cutoff|--cluster-cutoff=*|--plot-completed|--replot-sv|--replot-5pct|--pli-only|--redecode-4500) use_cache=false ;;
        esac
    done
    if [[ "$use_cache" == true ]]; then
        if [[ -f "$output/EUR/sv_plot_manifest.json" || -f "$output/partial_plots/EUR/sv_plot_manifest.json" ]]; then
            set -- --replot-sv "$@"
        else
            set -- --plot-completed "$@"
        fi
    fi
else
    output="$HOME/gamma_smc_plots/tmrca_lt4500_10kb_10k_pairs_popped"
    panel=(--popped-panel --sv-panel "${POPPED_ROOT:-$HOME/panel_popped_vcf}")
fi
runner=("$uv_bin" run --frozen --python 3.11 --with pysam==0.24.1 \
    --with google-crc32c==1.8.0 --with isal==1.9.1 \
    python scripts/plot_workbench_tmrca_4500.py \
    --source gs://rw-migration-aou-rw-fa99430f/gamma_smc/results_10k \
    --output "$output" \
    "${panel[@]}" --redecode-4500 --mask-filtered --threads 4)
if [[ ${1:-} == --popped-eur-all ]]; then
    shift
    merged="${MERGED_RESULTS:-$HOME/gamma_smc_plots/tmrca_lt4500_10kb_10k_pairs_truvari}"
    printf 'Preparing EUR TMRCA and popped SV results. Merged decode cache: %s\n' "$merged"
    "${runner[@]}" --populations EUR --reuse-merged-decodes "$merged" "$@"
    printf 'Preparing EUR masked and unmasked AF histograms.\n'
    "${runner[@]}" --populations EUR --sv-af-histogram "$@"
    printf 'Annotating EUR TMRCA clusters above 1.2%%.\n'
    "${runner[@]}" --populations EUR --cluster-cutoff .012 --annotate-peaks "$@"
    printf 'EUR results: %s/EUR\n' "$output"
else
    exec "${runner[@]}" "$@"
fi
