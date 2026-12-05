#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 2 ]; then
    printf 'Usage: %s /absolute/path/to/stage09_software /absolute/path/to/new_stage_output\n' "$0" >&2
    exit 2
fi
sources=$(cd "$(dirname "$0")" && pwd)
software=$(realpath "$1")
output=$(realpath -m "$2")
mkdir -- "$output"
cp -- "$sources"/{prepare.py,sides.py,analyze.py,verify_pyraf.py,extract.cl,calibrate.cl,sides.cl} "$output/"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
"$software/pyraf-env/bin/python" "$output/prepare.py" > "$output/prepare.log" 2>&1
cd "$output/scratch"
for script in extract calibrate; do
    timeout 60 "$software/irafcl_local.sh" -f "../$script.cl" > "../$script.log" 2>&1
done
"$software/pyraf-env/bin/python" ../sides.py
timeout 60 "$software/irafcl_local.sh" -f ../sides.cl > ../sides.log 2>&1
timeout 30 "$software/pyraf_local.sh" ../verify_pyraf.py > ../pyraf_verification.log 2>&1
"$software/pyraf-env/bin/python" ../analyze.py > ../analyze.log 2>&1
for sentinel in 'extract:EXTRACTIONS FINISHED' 'calibrate:DISPERSION FINISHED' 'sides:SIDE CALIBRATION FINISHED' 'pyraf_verification:PYRAF VERIFIED'; do
    grep -F -- "${sentinel#*:}" "../${sentinel%%:*}.log"
done
