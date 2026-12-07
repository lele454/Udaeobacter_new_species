#!/usr/bin/env python3
"""06_tygs_pairs.py - build the list of genome pairs that need dDDH and group them
into TYGS submissions.

Usage:
    python3 06_tygs_pairs.py <neighbours.tsv> <species_clusters.tsv> \
                             <types.tsv> <output.tsv> [max_per_job]

    [max_per_job]  largest submission size; default 25

Three reasons put a pair on the list:
  nearest    the nearest genome outside the species, for each type
  conflict   an outside neighbour above 95% ANI: two clusters that ANI joins and
             single linkage separated, or the reverse
  cohesion   a cluster whose minimum internal ANI falls below 95%: single linkage
             may have joined it through intermediates, and it may be more than
             one species

Duplicate pairs (A-B and B-A) enter once. Pairs are then grouped by connected
component, so that every pair of a component fits in one submission together
with that component's genomes.

Note on how this was finally used: the submission reported in the manuscript was
a single job holding all 40 type genomes plus the 22 non-type partners, because
the TYGS computes all pairwise comparisons among the uploaded genomes and the
manuscript reports the full type-versus-type matrix. This script's grouping is
kept because it identifies which partners are needed at all.

Output in English.
"""
import csv
import sys
from collections import defaultdict


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    viz_tsv, clu_tsv, tipos_tsv, saida = sys.argv[1:5]
    teto = int(sys.argv[5]) if len(sys.argv) > 5 else 25

    viz = list(csv.DictReader(open(viz_tsv), delimiter='\t'))
    membros = defaultdict(list)
    for r in csv.DictReader(open(clu_tsv), delimiter='\t'):
        membros[r['cluster']].append(r['genome'])
    epit = {}
    for t in csv.DictReader(open(tipos_tsv), delimiter='\t'):
        epit[t['Type genome']] = t.get('Existing epithet', '')

    def num(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    pares = {}

    def junta(a, b, motivo, ani):
        if not a or not b or a == b:
            return
        k = tuple(sorted((a, b)))
        if k in pares:
            if motivo not in pares[k]['reasons']:
                pares[k]['reasons'].append(motivo)
        else:
            pares[k] = {'reasons': [motivo], 'ani': ani}

    for r in viz:
        g = r['Type genome']
        viz_g = r.get('Nearest outside genome') or ''
        ani = num(r.get('Nearest outside ANI'))
        if viz_g:
            junta(g, viz_g, 'nearest', ani)
            if ani is not None and ani >= 95:
                junta(g, viz_g, 'conflict', ani)
        intra = num(r.get('Min intra-cluster ANI'))
        if intra is not None and intra < 95:
            for m in membros.get(r['Cluster'], []):
                if m != g:
                    junta(g, m, 'cohesion', intra)

    linhas = []
    for (a, b), d in sorted(pares.items()):
        linhas.append({
            'Genome A': a, 'Species A': epit.get(a, ''),
            'Genome B': b, 'Species B': epit.get(b, ''),
            'ANI': d['ani'] if d['ani'] is not None else '',
            'Reason': ';'.join(d['reasons']),
        })
    with open(saida, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0].keys()), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(linhas)
    print(f'>> {len(linhas)} pares distintos, escritos em {saida}')
    por_motivo = defaultdict(int)
    for d in linhas:
        for m in d['Reason'].split(';'):
            por_motivo[m] += 1
    for m, n in sorted(por_motivo.items(), key=lambda t: -t[1]):
        print(f'   {m:10s} {n}')

    # componentes conexas
    pai = {}

    def raiz(x):
        pai.setdefault(x, x)
        while pai[x] != x:
            pai[x] = pai[pai[x]]
            x = pai[x]
        return x

    for a, b in pares:
        ra, rb = raiz(a), raiz(b)
        if ra != rb:
            pai[ra] = rb
    comps = defaultdict(set)
    for a, b in pares:
        comps[raiz(a)].update((a, b))
    comps = sorted(comps.values(), key=len, reverse=True)
    print(f'\n>> {len(comps)} componentes conexas')

    lista = saida.replace('.tsv', '') + '_submissoes.txt'
    with open(lista, 'w') as fh:
        grandes = 0
        for i, c in enumerate(comps, 1):
            if len(c) > teto:
                grandes += 1
            fh.write(f'# job {i}: {len(c)} genomas\n')
            for g in sorted(c):
                fh.write(g + '\n')
            fh.write('\n')
    print(f'>> escrito {lista}')
    tam = [len(c) for c in comps]
    print(f'>> tamanhos: maior {max(tam)}, mediana {sorted(tam)[len(tam)//2]}, '
          f'total de genomas {sum(tam)}')
    if any(t > teto for t in tam):
        print(f'   !! {sum(1 for t in tam if t > teto)} componentes acima de '
              f'{teto} genomas: divida essas a mao, mantendo cada par junto')

    todos = sorted({g for c in comps for g in c})
    unico = saida.replace('.tsv', '') + '_genomas.txt'
    open(unico, 'w').write('\n'.join(todos) + '\n')
    print(f'>> {len(todos)} genomas distintos em {unico}')
    print('\n>> o TYGS em modo user-genome-only compara todos contra todos dentro')
    print('   da submissao, entao cada componente numa submissao cobre os pares')
    print('   dela e mais alguns de graca.')


if __name__ == '__main__':
    main()
