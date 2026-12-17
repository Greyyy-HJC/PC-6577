#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
python compare.py --plot
python lattice.py > /dev/null
python basis_test.py
python plateau.py
python spectrum.py
python plateau_plot.py
python validate.py
(
    cd experiment
    for module in audit shape curvature envelope validate
    do
        python "$module.py"
    done > results.txt
    tail -n 6 results.txt
    python pole.py
    python plot.py
)
python multit/diagnostic.py
python multit/plot.py
python hypercubic/hypercubic.py
python hypercubic/plot.py
(
    cd reconstruction
    python run.py > results.txt
    python validate.py >> results.txt
    tail -n 3 results.txt
    python plot.py
)
for module in leg_test ward separation validate anchors plot
do
    python "joint/$module.py"
done
echo 'All PC-6577 checks completed.'
