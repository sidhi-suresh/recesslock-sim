#!/usr/bin/env bash
# Builds the simulator, runs every case, and writes the summary spreadsheets.
# Needs: gcc, Python 3 with pandas and numpy. Takes about a minute.
set -e
cd "$(dirname "$0")"
gcc -O3 -march=native -o recess_sim src/recess_sim.c -lm
python3 scripts/make_cases.py
./recess_sim sweep car 1e-5 < cases_real_car.txt > results/raw_real_car.csv
./recess_sim sweep rig 1e-5 < cases_rig.txt > results/raw_rig.csv
python3 scripts/analyze.py > results/averages.txt
python3 scripts/make_readable.py
echo "Done. See results/summary_real_car.csv, results/summary_rig.csv and results/averages.txt"
# Realistic passive comparison (fore-aft bushing give)
python3 scripts/make_bushing_cases.py
if [ -f cases_bush_car.txt ]; then
  ./recess_sim sweep car 5e-6 < cases_bush_car.txt > results/raw_bushing_real_car.csv
  ./recess_sim sweep rig 5e-6 < cases_bush_rig.txt > results/raw_bushing_rig.csv
  python3 scripts/analyze_bushing.py > results/averages_vs_realistic_passive.txt
fi
