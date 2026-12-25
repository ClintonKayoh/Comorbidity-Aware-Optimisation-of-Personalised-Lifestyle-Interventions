"""Read a Boolean network in .bnet format and evaluate it."""
import ast, re

def read_bnet(path):
    rules = {}
    for line in open(path):
        line = line.split('#')[0].strip()
        if not line or line.lower().startswith('targets'):
            continue
        target, expr = [p.strip() for p in line.split(',', 1)]
        rules[target] = parse(expr)
    return rules

def parse(expr):
    """Turn '&, |, !' notation into a nested tuple tree: ('and',[...]), ('or',[...]), ('not',x), ('var',name), ('const',0/1)."""
    py = expr.replace('!', ' not ').replace('&', ' and ').replace('|', ' or ')
    py = re.sub(r'\b0\b', 'False', re.sub(r'\b1\b', 'True', py))
    return _conv(ast.parse(py.strip(), mode='eval').body)

def _conv(n):
    if isinstance(n, ast.BoolOp):
        return ('and' if isinstance(n.op, ast.And) else 'or', [_conv(v) for v in n.values])
    if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.Not):
        return ('not', _conv(n.operand))
    if isinstance(n, ast.Name):
        return ('var', n.id)
    if isinstance(n, ast.Constant):
        return ('const', int(bool(n.value)))
    raise ValueError(ast.dump(n))

def evaluate(tree, state):
    k = tree[0]
    if k == 'var':   return state[tree[1]]
    if k == 'const': return tree[1]
    if k == 'not':   return 1 - evaluate(tree[1], state)
    vals = [evaluate(t, state) for t in tree[1]]
    return int(all(vals)) if k == 'and' else int(any(vals))

def step(rules, state, pins=None):
    pins = pins or {}
    return {j: pins.get(j, evaluate(rules[j], state)) for j in rules}
