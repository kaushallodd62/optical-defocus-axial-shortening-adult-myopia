#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/fetch_geometry.py
B=data/raw/delshad-2020-biometry.xlsx
G=data/raw/feelpp-eye/Eye.step
D=data/derived

python3 analysis/myopia_defocus_benchmark.py "$B"
python3 analysis/myopia_recovery_benchmark.py "$B"
python3 analysis/myopia_break_response.py "$D/clear_break_hyperopic_means.csv"
python3 analysis/myopia_spacing.py "$D/clear_break_myopic_means.csv"
python3 analysis/myopia_repeatability.py "$B"
python3 analysis/myopia_adult_defocus_course.py
python3 analysis/myopia_reversal_identifiability.py
python3 analysis/myopia_full_recovery.py
python3 analysis/myopia_measurement_design.py
python3 analysis/myopia_wall_proxy.py "$B"
python3 analysis/myopia_adult_choroid_benchmark.py
python3 analysis/myopia_eye_mechanics.py "$G" --workbook "$B"
python3 analysis/myopia_eye_mechanics.py "$G" --workbook "$B" \
    --patch-width 0.75 --patch-width 2
python3 analysis/myopia_eye_mechanics.py "$G" --workbook "$B" \
    --expansion isotropic --expansion thickness \
    --patch-width 0.75 --patch-width 2 --patch-width 1000 \
    --foundation 0.001 --foundation 0.01 --foundation 0.1 --foundation 1 --foundation 10
python3 analysis/myopia_off_exposure.py "$G" "$B"
python3 analysis/myopia_chick_wall_proxy.py "$D/zhu_wallman_2009_chick_means.csv" \
    --recovery "$D/zhu_mcfadden_2020_chick_recovery.csv"
python3 analysis/myopia_pressure_check.py "$G"
python3 analysis/myopia_porcine_pressure.py \
    "$D/pavlatos_2018_pressure_displacement.csv" \
    --external "$D/whitford_2016_pressure_displacement.csv"
