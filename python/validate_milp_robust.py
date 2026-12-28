"""Validate the model-robust MILP (one copy of the dynamics per edge-removal variant) against the exact
enumeration written by c/exact_fixedpoint.c to results/robust_fixedpoint_opt.txt (run that first).
Horizon T = 9 equals the longest transient into a fixed point over all plans and networks (c/transient_length.c),
so the time-expanded MILP is exact for this goal."""
import os, random
from milp import solve_pinning
from common import NETWORK, ALLOWED, COST, edge_removal_variants, decode, HERE

variants = edge_removal_variants(NETWORK)
print("stuck-at variants:", len(variants))
exact = {}
for line in open(os.path.join(HERE, '..', 'results', 'robust_fixedpoint_opt.txt')):
    code, c = line.split(); exact[int(code)] = float(c)
random.seed(21)
codes = random.sample(sorted(exact), 12)
agree, times = 0, []
for code in codes:
    status, obj, plan, sec = solve_pinning([NETWORK] + variants, decode(code), {'mci': 0}, ALLOWED, COST, T=9, time_limit=600)
    times.append(sec); ok = status == 'Optimal' and abs(obj - exact[code]) < 1e-6; agree += ok
    print(f"patient {code}: exact {exact[code]}, MILP {obj} ({status}), {sec:.1f}s", flush=True)
print(f"model-robust: MILP optimum = exact enumeration for {agree}/{len(codes)} patients; "
      f"time mean {sum(times)/len(times):.1f}s, max {max(times):.1f}s")
