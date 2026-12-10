#!/bin/bash
# make_genes.sh REP [P]: simulate the 1,000 genes of test 7e (sim_genes.py, same gene seeds) on tree rREP with AliSim;
# REP: folder reps/rREP next to scripts/, made by sim_study.py simulate reps/rREP SEED. Needs iqtree3 (AliSim).
# writes few.fa/few.nex (23 genes) and many.fa/many.nex (1,000 genes, the 23 included), one charset per gene.
set -eu
R=$1; P=${2:-6}; T=$(cd "$(dirname "$0")/.." && pwd); cd $T/reps/r$R
[ -s many.fa ] && exit 0
python3 $T/scripts/sim_genes.py . $((5000 + R))
mkdir -p gene_aln
tail -n +2 genes.tsv | R=$R xargs -P $P -L 1 sh -c 'g=$0; n=$(expr ${g#g} + 0); iqtree3 --alisim gene_aln/$g -t gene_trees/$g.nwk -m "$6" --length $3 --seed $((R*10000+n)) --out-format fasta -nt 1 -redo -quiet >/dev/null 2>&1'
python3 - <<'PY'
def fa(p):
    d = {}
    for b in open(p).read().split('>')[1:]:
        n, s = b.split('\n', 1); d[n.split()[0]] = s.replace('\n', '')
    return d
rows = [l.split('\t') for l in open('genes.tsv').read().splitlines()[1:]]
cat = {}
for r in rows:
    a = fa(f'gene_aln/{r[0]}.fa')
    assert len(next(iter(a.values()))) == int(r[3]), r[0]
    for k, v in a.items(): cat.setdefault(k, []).append((r[1], v))
for name, keep in (('few', {'few'}), ('many', {'few', 'many'})):
    open(f'{name}.fa', 'w').write(''.join(f'>{k}\n' + ''.join(v for s, v in p if s in keep) + '\n' for k, p in cat.items()))
    L, pos = ['#nexus', 'begin sets;'], 1
    for r in rows:
        if r[1] in keep: L.append(f'  charset {r[0]} = {pos}-{pos + int(r[3]) - 1};'); pos += int(r[3])
    open(f'{name}.nex', 'w').write('\n'.join(L + ['end;']) + '\n')
    print(name, pos - 1, 'sites', len(cat), 'taxa')
PY
rm -rf gene_aln gene_trees
