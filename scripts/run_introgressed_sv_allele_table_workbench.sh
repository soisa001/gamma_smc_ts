#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
panel="${UNIFIED_ROOT:-$HOME/unified_popped_lenient_p70}"
ashg="${ASHG_ROOT:-$HOME/ashg_revised}"
out="${ALLELE_TABLE_OUT:-$panel/introgressed_sv_allele_table}"
mkdir -p "$out/resources"
exec > >(tee -a "$out/workbench.log") 2>&1
methods="${HMMIX_REPO:-$HOME/unified_sv_panel_code/allele_table_hmmix}"
rev=041da7e5d50573fa6ca8935118f369dedbb7f609
if [[ ! -d "$methods/.git" ]]; then
    mkdir -p "$(dirname "$methods")"
    git clone --no-checkout --single-branch -b refactor/postdecode-analysis git@github.com:soisa001/hmmix_aou.git "$methods"
    git -C "$methods" checkout --detach "$rev"
fi
if [[ "$(git -C "$methods" rev-parse HEAD)" != "$rev" ]]; then
    echo "Using supplied hmmix checkout at $(git -C "$methods" rev-parse HEAD); tested $rev"
fi
gtf="$methods/resources/genes/hg38.refGene.gtf.gz"
name=GRCh38-cCREs-V4.bed.gz
ccre="${CCRE_BED:-$out/resources/$name}"
ccresha=e93496a8b4e45a03f1c004bf52cab6ff905470a03ffb607fd4e39487aa368326
if [[ -z "${CCRE_BED:-}" && ! -s "$ccre" ]]; then
    run=$(python -c 'import json,sys; print(json.load(open(sys.argv[1])).get("run",""))' "$ashg/config.json")
    for candidate in "$run/results/static/phase13/$name" "$run/static/phase13/$name"; do
        if [[ -s "$candidate" ]]; then ccre="$candidate"; break; fi
    done
    if [[ ! -s "$ccre" ]]; then
        url=https://users.moore-lab.org/ENCODE-cCREs/Supplementary-Data/Supplementary-Data-1.GRCh38-cCREs-V4.bed.gz
        tmp=$(mktemp "$out/resources/ccre.XXXXXX")
        trap 'rm -f "$tmp"' EXIT
        curl --fail --location --retry 3 "$url" -o "$tmp"
        printf '%s  %s\n' "$ccresha" "$tmp" | sha256sum --check
        mv "$tmp" "$ccre"
    fi
fi
printf '%s  %s\n' "$ccresha" "$ccre" | sha256sum --check
uv_bin=.tools/uv-bin/uv
if [[ ! -x "$uv_bin" ]]; then bash scripts/bootstrap_singleton_tools.sh; fi
export PYTHONPATH="$methods/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$uv_bin" run --no-project --python 3.12 scripts/introgressed_sv_allele_table.py \
    --jobs "${JOBS:-4}" --panel "$panel" --ashg "$ashg" --out "$out" --gtf "$gtf" --ccre-bed "$ccre" "$@"
