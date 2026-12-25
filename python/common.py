"""Shared set-up for the MCI analyses: network, allowed habits, baseline costs and stuck-at variants."""
import itertools, os
from bnet import read_bnet, evaluate

HERE = os.path.dirname(os.path.abspath(__file__))
NETWORK = read_bnet(os.path.join(HERE, '..', 'data', 'dinwoodie_life.bnet'))
NODES = list(NETWORK)

# Habits that may be held, in their healthy direction only (computer use is excluded as a marker).
ALLOWED = {'numtrans': [1], 'oohhours': [1], 'numwalks': [1], 'meanws': [1], 'wsq3': [1], 'wscv': [0],
           'wssigma': [0], 'sleeplivroom': [0], 'ttib': [0, 1], 'timeasleep': [1], 'waso': [0], 'sleeplatency': [0]}
# Baseline effort costs (no comorbidity); identical to the table in c/mci_core.h.
COST = {('numtrans', 1): 1, ('oohhours', 1): 2, ('numwalks', 1): 2, ('meanws', 1): 3, ('wsq3', 1): 3,
        ('wscv', 0): 3, ('wssigma', 0): 3, ('sleeplivroom', 0): 1, ('ttib', 0): 2, ('ttib', 1): 1,
        ('timeasleep', 1): 2, ('waso', 0): 2, ('sleeplatency', 0): 2}
# Node order used for the integer state codes in the C programs (bit i = node i).
C_ORDER = "mci numtrans numfir oohhours wsq3 meanws numwalks wscv ttib wssigma timeasleep sleeplivroom waso compuse sleeplatency".split()


def substitute(tree, var, const):
    """Replace input `var` by a constant in a rule tree."""
    if tree[0] == 'var':   return ('const', const) if tree[1] == var else tree
    if tree[0] == 'const': return tree
    if tree[0] == 'not':   return ('not', substitute(tree[1], var, const))
    return (tree[0], [substitute(t, var, const) for t in tree[1]])


def inputs_of(tree):
    if tree[0] == 'var':   return {tree[1]}
    if tree[0] == 'const': return set()
    if tree[0] == 'not':   return inputs_of(tree[1])
    return set().union(*[inputs_of(t) for t in tree[1]])


def edge_removal_variants(rules):
    """All single-stuck-at variants: in rule j, fix one input to 0 or 1 when that changes the rule."""
    out = []
    for j in rules:
        ins = sorted(inputs_of(rules[j]))
        for v in ins:
            for c in (0, 1):
                t2 = substitute(rules[j], v, c)
                if any(evaluate(t2, dict(zip(ins, b))) != evaluate(rules[j], dict(zip(ins, b)))
                       for b in itertools.product((0, 1), repeat=len(ins))):
                    out.append({**rules, j: t2})
    return out


def decode(code):
    """Integer state code (C programs) -> dict node -> 0/1."""
    return {C_ORDER[i]: (code >> i) & 1 for i in range(len(C_ORDER))}
