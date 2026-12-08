#!/usr/bin/env bash
set -euo pipefail

usage() {
    printf 'Usage: %s [-rg TARGET_RG_NM] [-pl PERSISTENCE_LENGTH_NM] [-ms MIN_SEPARATION_NM] [-s SEED]\n' "${0##*/}"
}

target_rg_nm=100
persistence_length_nm=50
min_separation_nm=3
seed=
while (( $# )); do
    case $1 in
        -h|--help)
            usage
            printf '  -rg TARGET_RG_NM              Target radius of gyration in nm\n'
            printf '  -pl PERSISTENCE_LENGTH_NM     Persistence length in nm\n'
            printf '  -ms MIN_SEPARATION_NM         Minimum separation in nm\n'
            printf '  -s SEED                      Random seed (default: system entropy)\n'
            printf '  Outputs go into runs/RUN_NAME under the project directory.\n'
            exit 0
            ;;
        -rg|-pl|-ms|-s)
            if (( $# < 2 )) || [[ -z $2 || $2 == -[a-zA-Z]* || $2 == --* ]]; then
                printf '%s requires a value\n' "$1" >&2
                exit 2
            fi
            case $1 in
                -rg) target_rg_nm=$2 ;;
                -pl) persistence_length_nm=$2 ;;
                -ms) min_separation_nm=$2 ;;
                -s) seed=$2 ;;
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

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

if [[ -z $seed ]]; then
    seed=$(uv run --locked python 1_make_centerline.py random-seed)
fi

sequence=sequence.dat
attempts=100
run_name="rg${target_rg_nm}_pl${persistence_length_nm}_ms${min_separation_nm}_s${seed}"
if [[ $run_name == */* ]]; then
    printf 'Run parameters cannot contain slashes.\n' >&2
    exit 2
fi
run_dir="$PWD/runs/$run_name"
created_run_dir=false
if [[ -d $run_dir ]]; then
    printf 'Overwrite generated files in %s? [y/N] ' "$run_dir" >&2
    if ! read -r answer || [[ $answer != [yY] && $answer != [yY][eE][sS] ]]; then
        printf 'Run cancelled.\n' >&2
        exit 0
    fi
else
    mkdir -p -- "$PWD/runs"
    mkdir -- "$run_dir"
    created_run_dir=true
fi
prefix="$run_dir/$run_name"

printf 'Generating %s.centerline\n' "$prefix" >&2
uv run --locked python 1_make_centerline.py random \
    --sequence "$sequence" \
    --attempts "$attempts" \
    --persistence-length-nm "$persistence_length_nm" \
    --min-separation-nm "$min_separation_nm" \
    --target-rg-nm "$target_rg_nm" \
    --seed "$seed" \
    --output "$prefix.centerline" || {
    status=$?
    if [[ $created_run_dir == true ]]; then
        rmdir -- "$run_dir" 2>/dev/null || true
    fi
    exit "$status"
}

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

write_slurm_job() {
    local mode=$1
    shift
    local job_dir="$run_dir/${mode}_1"
    local job="$job_dir/slurm.$mode"
    mkdir -p -- "$job_dir"
    cp -- "in.$mode" "$job_dir/in.$mode"
    printf 'Generating %s\n' "$job" >&2
    {
        printf '#!/usr/bin/env bash\n'
        printf '#SBATCH --job-name=D-%s%s\n' "$mode" "${target_rg_nm//[[:space:]]/}"
        cat <<'SLURM'
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=04:00:00
#SBATCH --output=slurm-%x-%j.out

set -euo pipefail
SLURM
        printf 'cd -- %q\n' "$job_dir"
        printf 'lmp_path=%q\n' "$PWD/lmp"
        printf 'output=%q_${SLURM_JOB_ID}\n' "${prefix##*/}_$mode"
        cat <<'SLURM'
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
export FI_PROVIDER="${FI_PROVIDER:-shm}"
SLURM
        printf 'exec mpirun -np "$SLURM_NTASKS" "${LMP_PATH:-$lmp_path}" -in %q -var data %q' \
            "in.$mode" "../$run_name.data"
        if (( $# )); then
            printf ' -var rg_target_nm %q' "$1"
        fi
        printf ' -var output "$output" -log "$output.log"\n'
    } > "$job"
}

write_slurm_job md
write_slurm_job rg "$target_rg_nm"
