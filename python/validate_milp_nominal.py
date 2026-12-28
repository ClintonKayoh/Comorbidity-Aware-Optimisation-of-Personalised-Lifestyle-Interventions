"""Validate the MILP (python/milp.py) against exhaustive enumeration on the MCI network, nominal case.
Goal: reach an MCI-off steady state at minimum cost."""
import itertools, random
from bnet import step
from milp import solve_pinning
from common import NETWORK, NODES, ALLOWED, COST

def reaches_target(rules, x0, pins, tmax=60):
    s = {j: pins.get(j, x0[j]) for j in NODES}
    for _ in range(tmax):
        n = step(rules, s, pins)
        if n == s: return s['mci'] == 0
        s = n
    return False

options = [(j, v) for j in ALLOWED for v in ALLOWED[j]]
plans = [dict(c) for k in range(5) for c in itertools.combinations(options, k) if len({j for j, _ in c}) == k]
random.seed(11)
states = [dict(zip(NODES, b)) for b in itertools.product((0, 1), repeat=len(NODES))]
patients = [s for s in random.sample(states, 600) if s['mci'] == 1][:60]
agree, times = 0, []
for x0 in patients:
    best = min((sum(COST[j, v] for j, v in p.items()) for p in plans if reaches_target(NETWORK, x0, p)), default=None)
    status, obj, plan, sec = solve_pinning([NETWORK], x0, {'mci': 0}, ALLOWED, COST, T=8)
    times.append(sec); agree += status == 'Optimal' and best is not None and abs(obj - best) < 1e-6
print(f"nominal: MILP optimum = enumeration optimum for {agree}/{len(patients)} patients; "
      f"MILP time mean {sum(times)/len(times):.2f}s, max {max(times):.2f}s")
