"""Figures for the paper: (1) signed wiring diagram of the network (Graphviz), (2) mean optimal cost by
criterion and comorbidity profile, read from results/analysis_output.txt (run c/analysis first)."""
import itertools, os, re, subprocess
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from bnet import evaluate
from common import NETWORK, NODES, inputs_of, HERE

OUT = os.path.join(HERE, '..', 'paper', 'figures'); os.makedirs(OUT, exist_ok=True)

# ---- Figure 1: wiring diagram; edge sign = monotone effect of input i on f_j ----
def sign(j, i):
    ins = sorted(inputs_of(NETWORK[j])); up = down = False
    for b in itertools.product((0, 1), repeat=len(ins)):
        s = dict(zip(ins, b))
        if s[i]: continue
        lo = evaluate(NETWORK[j], s); hi = evaluate(NETWORK[j], {**s, i: 1})
        up |= hi > lo; down |= hi < lo
    return '+' if up and not down else '-' if down and not up else '±'

groups = {'mci': 'MCI', 'numtrans': 'act', 'numfir': 'act', 'oohhours': 'act', 'compuse': 'act',
          'wsq3': 'walk', 'meanws': 'walk', 'numwalks': 'walk', 'wscv': 'walk', 'wssigma': 'walk',
          'ttib': 'sleep', 'timeasleep': 'sleep', 'sleeplivroom': 'sleep', 'waso': 'sleep', 'sleeplatency': 'sleep'}
fill = {'MCI': '#f2d0d0', 'act': '#e8e8e8', 'walk': '#d6e6f8', 'sleep': '#d8f0e8'}
lines = ['digraph G {', 'graph [rankdir=LR, nodesep=0.25, ranksep=0.5, fontname="Helvetica"];',
         'node [shape=box, style="rounded,filled", fontname="Helvetica", fontsize=11, color="#555555"];',
         'edge [arrowsize=0.6, penwidth=1.1];']
for j in NODES:
    lines.append(f'"{j}" [fillcolor="{fill[groups[j]]}"{", penwidth=2" if j == "mci" else ""}];')
nedges = 0
for j in NODES:
    for i in sorted(inputs_of(NETWORK[j])):
        sg = sign(j, i); nedges += 1
        style = {'+': 'color="#257de0", arrowhead=normal', '-': 'color="#d03b3b", arrowhead=tee',
                 '±': 'color="#777777", arrowhead=dot, style=dashed'}[sg]
        lines.append(f'"{i}" -> "{j}" [{style}];')
lines.append('}')
dotfile = os.path.join(OUT, 'wiring.dot'); open(dotfile, 'w').write('\n'.join(lines))
subprocess.run(['dot', '-Tpdf', dotfile, '-o', os.path.join(OUT, 'wiring.pdf')], check=True)
print('wiring diagram:', nedges, 'edges')

# ---- Figure 2: mean optimal cost ----
txt = open(os.path.join(HERE, '..', 'results', 'analysis_output.txt')).read().split('=== PART 2')[0]
crit = ['Nominal', 'Timing-robust', 'Model-robust', 'Combined (timing + model)']
groups2 = ['none', 'arthritis', 'insomnia', 'both']
data = {}
for block in txt.split('\n-- ')[1:]:
    name = block.split(' --')[0]
    for g in groups2:
        m = re.search(r'\[' + g + r'\s*\]\s+curable\s+[\d.]+%\s+mean cost\s+([\d.]+)', block)
        data[name, g] = float(m.group(1))
labels = ['Nominal', 'Timing-robust', 'Model-robust', 'Combined']
names = {'none': 'No comorbidity', 'arthritis': 'Arthritis', 'insomnia': 'Insomnia', 'both': 'Both'}
colors = ['#257de0', '#f47230', '#00b894', '#f2a600']
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})
fig, ax = plt.subplots(figsize=(6.2, 3.0))
w = 0.19
for k, g in enumerate(groups2):
    xs = [c + (k - 1.5) * (w + 0.012) for c in range(4)]
    ys = [data[c, g] for c in crit]
    ax.bar(xs, ys, width=w, color=colors[k], label=names[g], edgecolor='white', linewidth=0.8, zorder=3)
    for x, y in zip(xs, ys):
        ax.text(x, y + 0.15, f'{y:.2f}', ha='center', va='bottom', fontsize=6.3, color='#333333')
ax.set_xticks(range(4)); ax.set_xticklabels(labels)
ax.set_ylabel('Mean minimum cost per profile')
ax.grid(axis='y', color='#e7e7e7', linewidth=0.6, zorder=0)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
for s in ('left', 'bottom'): ax.spines[s].set_color('#c2c2c2')
ax.legend(frameon=False, ncol=4, loc='upper left', fontsize=7.5, bbox_to_anchor=(0, 1.12))
ax.set_ylim(0, max(data.values()) * 1.12)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'mean_cost.pdf')); fig.savefig(os.path.join(OUT, 'mean_cost.png'), dpi=160)
print('mean cost figure written')

# ---- Figure 3: cost of robustness against the number of tolerated failing variants ----
rows = {}
for line in open(os.path.join(HERE, '..', 'results', 'tolerance_sweep_dedup_output.txt')):
    m = re.match(r'(nominal|\d+)\s+(none|arthritis|insomnia|both)\s+([\d.]+)', line)
    if m: rows[m.group(1), m.group(2)] = float(m.group(3))
ks = sorted(int(k) for k, _ in rows if k != 'nominal' and int(k) <= 10)
ks = sorted(set(ks))
fig, ax = plt.subplots(figsize=(6.2, 3.0))
for k, g in enumerate(groups2):
    ys = [rows[str(t), g] for t in ks]
    ax.plot(ks, ys, color=colors[k], linewidth=2, marker='o', markersize=4, label=names[g], zorder=3)
    ax.text(ks[0] - 0.25, ys[0], f'{ys[0]:.2f}', ha='right', va='center', fontsize=6.5, color='#333333')
ax.set_xticks(ks); ax.set_xlim(-1.4, max(ks) + 0.4)
ax.set_xlabel('Number of distinct variant networks in which the plan may fail ($k$)')
ax.set_ylabel('Mean minimum cost per profile')
ax.grid(axis='y', color='#e7e7e7', linewidth=0.6, zorder=0)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
for s in ('left', 'bottom'): ax.spines[s].set_color('#c2c2c2')
ax.legend(frameon=False, ncol=4, loc='upper left', fontsize=7.5, bbox_to_anchor=(0, 1.12))
ax.set_ylim(0, 9.5)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'tolerance.pdf')); fig.savefig(os.path.join(OUT, 'tolerance.png'), dpi=160)
print('tolerance figure written')
