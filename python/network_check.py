"""Check that the transcribed network reproduces the attractor results reported by Dinwoodie (2016).
Optionally cross-check against the PyBoolNet repository copy:  python network_check.py path/to/dinwoodie_life.bnet"""
import itertools, sys
from bnet import read_bnet, step
from common import NETWORK, NODES

states = [dict(zip(NODES, b)) for b in itertools.product((0, 1), repeat=len(NODES))]
key = lambda s: tuple(s[j] for j in NODES)
nxt = {key(s): key(step(NETWORK, s)) for s in states}
attractor_of = {}
for s in nxt:
    path, y = [], s
    while y not in path:
        path.append(y); y = nxt[y]
    attractor_of[s] = frozenset(path[path.index(y):])
attractors = set(attractor_of.values())
mci = NODES.index('mci')
size = lambda a: len(a)
print("attractors:", len(attractors), "| fixed points:", sum(size(a) == 1 for a in attractors),
      "| 2-cycles:", sum(size(a) == 2 for a in attractors))
print("fixed points with MCI off:", sum(size(a) == 1 and next(iter(a))[mci] == 0 for a in attractors),
      "| 2-cycles with MCI off:", sum(size(a) == 2 and all(x[mci] == 0 for x in a) for a in attractors))
# steady state 01101 10000 00000 in the paper's node order
paper_order = "mci numtrans numfir oohhours wsq3 meanws numwalks wscv ttib wssigma timeasleep sleeplivroom waso compuse sleeplatency".split()
target = dict(zip(paper_order, map(int, "011011000000000")))
basin = sum(1 for s in nxt if attractor_of[s] == frozenset([key(target)]))
print("basin size of steady state 01101 10000 00000:", basin, "(paper: 3456)")
if len(sys.argv) > 1:
    other = read_bnet(sys.argv[1])
    bad = sum(step(NETWORK, s) != step(other, s) for s in states)
    print("states where this transcription and", sys.argv[1], "disagree:", bad, "of", len(states))

# How much of the attractor structure comes from the small sleep loop (ttib <-> timeasleep swap each step)?
ti, ta = NODES.index('ttib'), NODES.index('timeasleep')
cycles = [a for a in attractors if size(a) == 2]
osc = [a for a in cycles if len({x[ti] for x in a}) == 2]
print("2-cycles in which ttib (and timeasleep) oscillate:", len(osc), "of", len(cycles))
others = [a for a in cycles if a not in osc]
changing = {}
for a in others:
    x, y = tuple(a)
    for k, j in enumerate(NODES):
        if x[k] != y[k]: changing[j] = changing.get(j, 0) + 1
print("nodes that oscillate in the remaining 2-cycles:", changing)
wi = NODES.index('waso')
sleep_loop = [a for a in cycles if len({x[ti] for x in a}) == 2 or len({x[wi] for x in a}) == 2]
print("2-cycles in which a sleep loop (ttib/timeasleep or waso/sleeplatency) oscillates:", len(sleep_loop), "of", len(cycles))
# share of MCI-positive profiles with ttib != timeasleep (these start the ttib/timeasleep oscillation)
mis = sum(1 for s in states if s['mci'] == 1 and s['ttib'] != s['timeasleep'])
print("MCI-positive profiles with ttib != timeasleep:", mis, "of", sum(s['mci'] for s in states))
