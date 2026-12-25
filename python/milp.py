"""Time-expanded MILP for minimum-cost persistent intervention ("pinning") on a Boolean network.

Decision: u_plus[j] = 1 holds node j at 1, u_minus[j] = 1 holds it at 0 (never both).
Dynamics: synchronous, x[j,t+1] = f_j(x[.,t]) unless node j is held.
Goal: by time T the state is a fixed point of the held network and satisfies the target values.
Model robustness: one copy of the dynamics per network variant, all sharing the same decision u.
"""
import pulp
from bnet import read_bnet


def linearise(prob, tree, x, t, name, cache):
    """Return a PuLP expression equal to the Boolean value of `tree` at time t (auxiliary binaries for AND/OR)."""
    kind = tree[0]
    if kind == 'var':
        return x[tree[1], t]
    if kind == 'const':
        return tree[1]
    if kind == 'not':
        return 1 - linearise(prob, tree[1], x, t, name, cache)
    key = (repr(tree), t)
    if key in cache:
        return cache[key]
    parts = [linearise(prob, c, x, t, name, cache) for c in tree[1]]
    z = pulp.LpVariable(f"z_{name}_{len(cache)}_{t}", cat='Binary')
    if kind == 'and':                      # z = min(parts)
        for p in parts:
            prob += z <= p
        prob += z >= pulp.lpSum(parts) - (len(parts) - 1)
    else:                                  # z = max(parts)
        for p in parts:
            prob += z >= p
        prob += z <= pulp.lpSum(parts)
    cache[key] = z
    return z


def solve_pinning(networks, x0, target, controllable, cost, T, time_limit=60, msg=False, min_fraction=1.0):
    """networks: list of rule dicts (first = nominal, others = variants that must also succeed).
    x0: dict node -> 0/1 initial state. target: dict node -> required value at the fixed point.
    controllable: dict node -> list of allowed held values (e.g. [1] or [0, 1]).
    cost: dict (node, value) -> cost. Returns (status, objective, plan, seconds)."""
    nodes = list(networks[0])
    prob = pulp.LpProblem("pinning", pulp.LpMinimize)
    up = {j: pulp.LpVariable(f"up_{j}", cat='Binary') for j in controllable if 1 in controllable[j]}
    dn = {j: pulp.LpVariable(f"dn_{j}", cat='Binary') for j in controllable if 0 in controllable[j]}
    for j in controllable:
        if j in up and j in dn:
            prob += up[j] + dn[j] <= 1
    prob += pulp.lpSum(cost[j, 1] * up[j] for j in up) + pulp.lpSum(cost[j, 0] * dn[j] for j in dn)
    U = lambda j: up.get(j, 0)
    D = lambda j: dn.get(j, 0)

    # y[s] = 1 if the plan must (and does) succeed in network s; the nominal network (s = 0) always must
    y = {s: pulp.LpVariable(f"y_{s}", cat='Binary') for s in range(len(networks))}
    prob += y[0] == 1
    if len(networks) > 1:
        prob += pulp.lpSum(y[s] for s in range(1, len(networks))) >= min_fraction * (len(networks) - 1) - 1e-9
    for s, rules in enumerate(networks):
        x = {(j, t): pulp.LpVariable(f"x{s}_{j}_{t}", cat='Binary') for j in nodes for t in range(T + 2)}
        cache = {}
        for j in nodes:                                   # initial state, with held nodes overriding x0
            prob += x[j, 0] >= U(j)
            prob += x[j, 0] <= 1 - D(j)
            prob += x[j, 0] <= x0[j] + U(j)
            prob += x[j, 0] >= x0[j] - D(j)
        for t in range(T + 1):                            # dynamics from t to t+1
            for j in nodes:
                f = linearise(prob, rules[j], x, t, f"{s}_{j}", cache)
                prob += x[j, t + 1] >= U(j)
                prob += x[j, t + 1] <= 1 - D(j)
                prob += x[j, t + 1] <= f + U(j)
                prob += x[j, t + 1] >= f - D(j)
        for j in nodes:                                   # fixed point at time T (enforced only if y[s] = 1)
            prob += x[j, T + 1] - x[j, T] <= 1 - y[s]
            prob += x[j, T] - x[j, T + 1] <= 1 - y[s]
        for j, v in target.items():                       # target values at the fixed point (if y[s] = 1)
            if v == 1: prob += x[j, T] >= y[s]
            else:      prob += x[j, T] <= 1 - y[s]

    solver = pulp.HiGHS(msg=msg, timeLimit=time_limit)
    prob.solve(solver)
    status = pulp.LpStatus[prob.status]
    plan = {}
    if status == 'Optimal':
        plan = {**{j: 1 for j in up if up[j].value() > 0.5}, **{j: 0 for j in dn if dn[j].value() > 0.5}}
    return status, pulp.value(prob.objective), plan, prob.solutionTime
