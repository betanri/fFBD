"""Check of the move of groups of fossils (regraft_fossil_clade): tiny tree ((A,B),(C,D)) with fixed ages and two fossils F, G
with the same characters. Long runs with the move (on) and without it (--no-moves regraft_fossil_clade, off), with characters and
without (--no-data), two chains each; the topologies (fossils included, sampled ancestors marked) must have the same distribution.

  W=./ffbd; for d in data nodata; do for s in 1 2; do
    $W run tiny_two_fossils.txt --prefix f2_on_${d}_$s --seed $((s+20)) --gens 50000000 --print 5000000 --tree-print 2000 --burnin 500000 [--no-data]
    $W run tiny_two_fossils.txt --prefix f2_off_${d}_$s ... --no-moves regraft_fossil_clade [--no-data]; done; done
  python3 fossil_clade_check.py   (in the folder of the runs) -> table on stdout
"""
import re, collections
def parse(s):
    s = re.sub(r"\[[^\]]*\]", "", s.strip()).rstrip(';'); i = 0
    def node():
        nonlocal i
        ch = []; name = None; ln = 0.0
        if s[i] == '(':
            i += 1
            while True:
                ch.append(node())
                if s[i] == ',': i += 1; continue
                if s[i] == ')': i += 1; break
        m = re.match(r"[^,():;]+", s[i:])
        if m: name = m.group(0) if not ch else None; i += len(m.group(0))
        if i < len(s) and s[i] == ':':
            i += 1; m = re.match(r"[-0-9.eE+]+", s[i:]); ln = float(m.group(0)); i += len(m.group(0))
        return (ch, name, ln)
    return node()
def key(t):
    cl = []; sa = []
    def r(n):
        ch, name, ln = n
        if not ch:
            if ln < 1e-9: sa.append(name)
            return frozenset([name])
        S = frozenset().union(*[r(c) for c in ch]); cl.append(''.join(sorted(S))); return S
    r(t); return ' '.join(sorted(cl)) + (' SA:' + ','.join(sorted(sa)) if sa else '')
def freq(files):
    c = collections.Counter(); n = 0
    for f in files:
        L = open(f).read().splitlines(); k = len(L[0].split('\t')) - 1
        for s in [l.split('\t')[k] for l in L[1:] if l.strip()]: c[key(parse(s))] += 1; n += 1
    return {k: v / n for k, v in c.items()}
tv = lambda a, b: sum(abs(a.get(k, 0) - b.get(k, 0)) for k in set(a) | set(b)) / 2
pfg = lambda a: sum(v for k, v in a.items() if ' FG' in ' ' + k.split(' SA')[0] + ' ' and (' FG ' in ' ' + k.split(' SA')[0] + ' '))
print('data\tP_FG_clade_on\tP_FG_clade_off\tTV_on_vs_off\tTV_chains_on\tTV_chains_off')
for d in ['data', 'nodata']:
    on = [freq(['f2_on_%s_%d.trees' % (d, s)]) for s in (1, 2)]; off = [freq(['f2_off_%s_%d.trees' % (d, s)]) for s in (1, 2)]
    a = freq(['f2_on_%s_%d.trees' % (d, s) for s in (1, 2)]); b = freq(['f2_off_%s_%d.trees' % (d, s) for s in (1, 2)])
    print('%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f' % (d, pfg(a), pfg(b), tv(a, b), tv(*on), tv(*off)))
