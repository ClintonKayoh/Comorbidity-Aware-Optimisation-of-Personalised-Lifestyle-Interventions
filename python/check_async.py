"""Independent check (run c/dump_async first) of the asynchronous classifier used for the timing-robust and combined criteria in c/analysis.c.
A patient is cured if every attractor (terminal strongly connected component of the asynchronous
state-transition graph) reachable from the start state has MCI off."""
import random
import networkx as nx
from bnet import evaluate
from common import NETWORK, NODES

def successors(s, pins):
    out = []
    for i, j in enumerate(NODES):
        fj = pins.get(j, evaluate(NETWORK[j], dict(zip(NODES, s))))
        if fj != s[i]:
            out.append(s[:i] + (fj,) + s[i + 1:])
    return out

def cured(x0, pins):
    s = tuple(pins.get(j, x0[i]) for i, j in enumerate(NODES))
    seen, stack = {s}, [s]
    while stack:
        u = stack.pop()
        for w in successors(u, pins):
            if w not in seen: seen.add(w); stack.append(w)
    G = nx.DiGraph(); G.add_nodes_from(seen)
    G.add_edges_from((u, w) for u in seen for w in successors(u, pins))
    C = nx.condensation(G); mci = NODES.index('mci')
    return not any(C.out_degree(c) == 0 and any(u[mci] for u in C.nodes[c]['members']) for c in C.nodes)

import os
from common import C_ORDER, decode, HERE
def load(name):
    return {int(a): int(b) for a, b in (l.split() for l in open(os.path.join(HERE, '..', 'results', name)))}
random.seed(3)
mci_on = [c for c in range(1 << 15) if c & 1]
sample = random.sample(mci_on, 300)
for pins, name, f in [({}, "no plan", "async_noplan.txt"), ({'ttib': 0}, "ttib=0", "async_ttib0.txt")]:
    c_result = load(f); agree = cured_count = 0
    for code in sample:
        d = decode(code); x0 = tuple(d[j] for j in NODES)
        r = cured(x0, pins); cured_count += r; agree += (r == bool(c_result[code]))
    print(f"{name}: Python cures {cured_count}/{len(sample)} sampled patients; agrees with C on {agree}/{len(sample)}")
