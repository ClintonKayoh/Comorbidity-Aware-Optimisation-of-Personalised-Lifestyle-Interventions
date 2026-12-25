#!/usr/bin/env bash
# Reproduces every number, table and figure in the paper. Outputs go to results/, figures to paper/figures/.
# Total time: roughly 1 hour on a laptop; the model-robust MILP validation is the slowest step
# (about 2-5 minutes per patient). Requires gcc, Python 3 and the packages in requirements.txt;
# the wiring-diagram figure also needs Graphviz ("dot").
set -e
cd "$(dirname "$0")/c"
for f in analysis tolerance_sweep intervention_set two_errors critical_links exact_fixedpoint transient_length dump_async exploratory_with_compuse; do
  gcc -O3 -march=native -o "$f" "$f.c"
done
./analysis                 > ../results/analysis_output.txt                 # Tables 4, 5, 8, 9; nesting check; Figure 2 (about 7 min)
./tolerance_sweep          | tee ../results/tolerance_sweep_output.txt      # Table 6, Figure 3, variant statistics (Section 4.3)
./intervention_set         | tee ../results/intervention_set_output.txt     # Table 7 (restricted intervention sets)
./two_errors               > ../results/two_errors_output.txt               # Section 5.6: two simultaneous errors (about 20 min)
./critical_links           > ../results/critical_links_output.txt           # Section 5.4 (leave-one-out and mechanism)
./exact_fixedpoint         | tee ../results/exact_fixedpoint_output.txt     # Sections 5.1 and 5.5
./transient_length         | tee ../results/transient_length_output.txt     # MILP horizon (Section 4.7)
./dump_async               | tee ../results/dump_async_output.txt           # input for check_async.py
./exploratory_with_compuse > ../results/exploratory_with_compuse_output.txt # why computer use is excluded (Section 4.2)
cd ../python
python3 network_check.py "$@"    | tee ../results/network_check_output.txt  # Section 3: reproduces Dinwoodie (2016); sleep-loop counts
# (optional: ./run_all.sh path/to/pyboolnet/dinwoodie_life.bnet also cross-checks against the PyBoolNet copy)
python3 check_async.py           | tee ../results/check_async_output.txt    # Section 5.1
python3 validate_milp_nominal.py | tee ../results/validate_milp_nominal_output.txt
python3 validate_milp_robust.py  | tee ../results/validate_milp_robust_output.txt
python3 make_figures.py                                                     # Figures 1, 2 and 3
