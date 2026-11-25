#!/usr/bin/env bash
set -euo pipefail

usage() {
    printf 'Usage: %s [-rg TARGET_RG_NM] [-pl PERSISTENCE_LENGTH_NM] [-ms MIN_SEPARATION_NM] [-s SEED] [-o OUTPUT_DIR]\n' "${0##*/}"
}

target_rg_nm=100
persistence_length_nm=50
min_separation_nm=3
seed=40
output_dir=
while (( $# )); do
    case $1 in
        -h|--help)
            usage
            printf '  -rg TARGET_RG_NM              Target radius of gyration in nm\n'
            printf '  -pl PERSISTENCE_LENGTH_NM     Persistence length in nm\n'
            printf '  -ms MIN_SEPARATION_NM         Minimum separation in nm\n'
            printf '  -s SEED                      Random seed\n'
            printf '  -o OUTPUT_DIR                Write outputs to this folder (default: project directory)\n'
            exit 0
            ;;
        -rg|-pl|-ms|-s|-o)
            if (( $# < 2 )) || [[ -z $2 || $2 == -[a-zA-Z]* || $2 == --* ]]; then
                printf '%s requires a value\n' "$1" >&2
                exit 2
            fi
            case $1 in
                -rg) target_rg_nm=$2 ;;
                -pl) persistence_length_nm=$2 ;;
                -ms) min_separation_nm=$2 ;;
                -s) seed=$2 ;;
                -o) output_dir=$2 ;;
            esac
            shift 2
            ;;
        *)
            printf 'Unexpected argument: %s\n' "$1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

if ! command -v uv >/dev/null 2>&1; then
    printf 'uv is required. Install uv and ensure it is on PATH.\n' >&2
    exit 127
fi

if [[ -n $output_dir ]]; then
    if [[ $output_dir != /* ]]; then
        output_dir="$PWD/$output_dir"
    fi
    mkdir -p -- "$output_dir"
fi

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

sequence=sequence.dat
attempts=200
prefix="rg${target_rg_nm}_pl${persistence_length_nm}_ms${min_separation_nm}_s${seed}"
if [[ -n $output_dir ]]; then
    prefix="${output_dir%/}/$prefix"
fi

printf 'Generating %s.centerline\n' "$prefix" >&2
uv run --locked python 1_make_centerline.py random \
    --sequence "$sequence" \
    --attempts "$attempts" \
    --persistence-length-nm "$persistence_length_nm" \
    --min-separation-nm "$min_separation_nm" \
    --target-rg-nm "$target_rg_nm" \
    --seed "$seed" \
    --output "$prefix.centerline"

printf 'Generating %s.data\n' "$prefix" >&2
uv run --locked python 2_centerline_to_data.py \
    --sequence "$sequence" \
    --centerline "$prefix.centerline" \
    --output "$prefix.data"

printf 'Generating %s.pdb\n' "$prefix" >&2
uv run --locked python 3_convert_traj.py \
    --resolution aa \
    --input "$prefix.data" \
    --output "$prefix.pdb"
