#!/usr/bin/env python3
"""tree_table.py MODEL_TSV FORMAT TREEFILE OUT_TSV [ROOT_AGE]

Reads sampled trees with fossils as tips (FORMAT: mrbayes = a .t file with a translate block; revbayes = a .trees file,
tab-separated with the newick in the last column) and writes one row per tree: the age of every living-species node,
the number of sampled ancestors, and the age and sampled-ancestor state of every fossil. A fossil is a sampled
ancestor when its branch length is 0 (both programs write sampled ancestors as zero-length tips).
It also checks every tree against the model: root age, clade constraints and the fixed tree of living species, and
prints the number of trees that break each rule. Pure Python (no numpy), so it runs on the cluster.
"""
import re, sys

model, fmt, tf, out = sys.argv[1:5]
ROOT = float(sys.argv[5]) if len(sys.argv) > 5 else None
nodes, cons, flist = [], [], None
for line in open(model):
    k, _, v = line.rstrip('\n').partition('\t')
    if k.startswith('node_'): nodes.append((k[5:], v.split(',')))
    elif k.startswith('constraint_'): cons.append((k[11:], v.split(',')))
    elif k == 'root_age' and ROOT is None: ROOT = float(v)
    elif k == 'fossil_list': flist = v.split(',')
living = set(max((m for _, m in nodes), key=len))

def parse(s):
    """newick -> (children dict, parent dict, branch length dict, names dict); node ids are ints"""
    s = re.sub(r'\[[^\]]*\]', '', s).strip().rstrip(';')
    ch, par, bl, nm = {}, {}, {}, {}
    st = []; cur = None; i = 0; nid = 0; n = len(s)
    root = None
    while i < n:
        c = s[i]
        if c == '(':
            v = nid; nid += 1; ch[v] = []
            if st: ch[st[-1]].append(v); par[v] = st[-1]
            else: root = v
            st.append(v); cur = v; i += 1
        elif c == ',': i += 1
        elif c == ')': cur = st.pop(); i += 1
            # a label or branch length may follow
        elif c == ':':
            j = i + 1
            while j < n and s[j] not in ',()': j += 1
            bl[cur] = float(s[i + 1:j]); i = j
        else:
            j = i
            while j < n and s[j] not in ':,()': j += 1
            lab = s[i:j].strip(); i = j
            if lab and (cur is None or s[i - len(lab) - 1] in '(,'):   # a tip
                v = nid; nid += 1; ch[v] = []; nm[v] = lab
                if st: ch[st[-1]].append(v); par[v] = st[-1]
                cur = v
    return root, ch, par, bl, nm

def trees():
    if fmt == 'mrbayes':
        tr = {}; intr = False
        for line in open(tf):
            t = line.strip()
            if t.lower().startswith('translate'): intr = True; continue
            if intr:
                for part in t.rstrip(';').split(','):
                    p = part.split()
                    if len(p) == 2: tr[p[0]] = p[1]
                if t.endswith(';'): intr = False
                continue
            if t.lower().startswith('tree '):
                g = int(re.match(r'tree\s+gen\.(\d+)', t, re.I).group(1))
                yield g, t.split('=', 1)[1], tr
    else:
        hdr = None
        for line in open(tf):
            p = line.rstrip('\n').split('\t')
            if hdr is None: hdr = p; continue
            yield int(p[0]), p[-1], {}

fossils = sorted(flist) if flist else sorted(set().union(*[set(m) for _, m in cons]) - living)
cols = ['gen'] + [f'age_{a}' for a, _ in nodes] + ['num_samp_anc'] + [f'age_{f}' for f in fossils] + [f'sa_{f}' for f in fossils]
bad = {'root_age': 0, 'living_tree': 0}; bad.update({f'clade_{c}': 0 for c, _ in cons})
nt = 0
with open(out, 'w') as fo:
    fo.write('\t'.join(cols) + '\n')
    for g, s, tr in trees():
        root, ch, par, bl, nm = parse(s)
        nm = {v: tr.get(x, x) for v, x in nm.items()}
        depth = {root: 0.0}; order = [root]
        for v in order:
            for c in ch[v]: depth[c] = depth[v] + bl.get(c, 0.0); order.append(c)
        tips = {}
        for v in reversed(order): tips[v] = {nm[v]} if not ch[v] else set().union(*(tips[c] for c in ch[v]))
        ldep = [depth[v] for v, x in nm.items() if x in living]
        ref = sum(ldep) / len(ldep)
        age = {v: ref - depth[v] for v in order}
        byname = {x: v for v, x in nm.items()}
        def mrca(S):
            best = root
            for v in order:
                if ch[v] and S <= tips[v] and len(tips[v]) < len(tips[best]): best = v
            return best
        row = [str(g)]
        for a, m in nodes: row.append(f'{age[mrca(set(m))]:.6f}')
        sa = {f: int(bl.get(byname[f], 1.0) < 1e-8) for f in fossils}
        row.append(str(sum(sa.values())))
        row += [f'{max(age[byname[f]], 0.0):.6f}' for f in fossils] + [str(sa[f]) for f in fossils]
        fo.write('\t'.join(row) + '\n'); nt += 1
        if ROOT is not None and abs(age[root] - ROOT) > 1e-4: bad['root_age'] += 1
        for c, m in cons:
            if tips[mrca(set(m))] != set(m): bad[f'clade_{c}'] += 1
        if any((tips[mrca(set(m))] & living) != set(m) for _, m in nodes): bad['living_tree'] += 1
print(f'{tf}: {nt} trees; trees breaking a rule: ' + ', '.join(f'{k} {v}' for k, v in bad.items()))
