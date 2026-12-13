#!/usr/bin/env python3
"""04_neighbour_ani_matrix.py - nearest-neighbour ANI of each type and the
sequencing technology of the type genome. Reads a skani TRIANGLE, in lower or
full format; see 04_neighbour_ani.py for the pair-list variant used for the
manuscript.

Usage:
    python3 04_neighbour_ani_matrix.py <skani_triangle.tsv> <species_clusters.tsv> \
                                       <types40.tsv> <output.tsv>

For each type genome it returns:
  - the minimum ANI within its own cluster (cohesion of the species)
  - the nearest neighbour OUTSIDE the cluster, with its ANI and its species
  - the sequencing technology and the assembler, from NCBI

Pairs absent from the skani output fell below the tool's screening threshold;
that is absence of measurement, not an ANI of zero, and it is reported as such.

Output in English.
"""
import csv
import json
import os
import shutil
import subprocess
import sys

LONGA = ('mmlong2', 'flye', 'canu', 'hifiasm', 'metamdbg', 'wtdbg', 'nextdenovo',
         'raven', 'shasta', 'nanopore', 'pacbio', 'oxford', 'revio', 'promethion',
         'minion', 'gridion', 'sequel')
CURTA = ('megahit', 'spades', 'idba', 'velvet', 'soapdenovo', 'illumina',
         'novaseq', 'hiseq', 'nextseq', 'miseq', 'bgiseq', 'dnbseq')


def le_triangulo(p):
    """Devolve {(a,b): ani} simetrico."""
    nomes, vals = [], []
    with open(p, errors='replace') as fh:
        primeira = fh.readline().strip()
        if not primeira.split('\t')[0].strip().isdigit():
            fh.seek(0)
        for linha in fh:
            c = linha.rstrip('\n').split('\t')
            if not c or not c[0].strip():
                continue
            # a primeira linha do triangulo inferior nao tem valores: o nome
            # entra de todo modo, ou todos os indices deslocam
            nomes.append(os.path.basename(c[0]).rsplit('.fna', 1)[0]
                         .rsplit('.fa', 1)[0])
            vals.append(c[1:])
    d = {}
    for i, linha in enumerate(vals):
        for j, v in enumerate(linha):
            if j >= len(nomes) or i == j:
                continue
            try:
                x = float(v)
            except ValueError:
                continue
            if x <= 0:
                continue
            a, b = nomes[i], nomes[j]
            if d.get((a, b), 0) < x:
                d[(a, b)] = x
                d[(b, a)] = x
    print(f'>> triangulo: {len(nomes)} genomas, {len(d)//2} pares com ANI')
    return d, nomes


def tecnologia(accs, tam=40):
    exe = shutil.which('datasets')
    if not exe:
        print('   !! `datasets` nao encontrado; tecnologia sai vazia')
        return {}
    out = {}
    for i in range(0, len(accs), tam):
        r = subprocess.run([exe, 'summary', 'genome', 'accession',
                            *accs[i:i + tam], '--as-json-lines'],
                           capture_output=True, text=True)
        for linha in r.stdout.splitlines():
            if not linha.strip().startswith('{'):
                continue
            try:
                d = json.loads(linha)
            except json.JSONDecodeError:
                continue
            inf = d.get('assembly_info', {}) or {}
            out[d.get('accession')] = {
                'method': inf.get('assembly_method', ''),
                'tech': inf.get('sequencing_tech', ''),
            }
    print(f'>> tecnologia: {len(out)}/{len(accs)}')
    return out


def classifica(txt):
    t = (txt or '').lower()
    tem_l = any(k in t for k in LONGA)
    tem_c = any(k in t for k in CURTA)
    if tem_l and tem_c:
        return 'hybrid'
    if tem_l:
        return 'long read'
    if tem_c:
        return 'short read'
    return 'undetermined'


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    tri_tsv, clu_tsv, tipos_tsv, saida = sys.argv[1:5]

    ani, nomes = le_triangulo(tri_tsv)
    cluster, especie = {}, {}
    for r in csv.DictReader(open(clu_tsv), delimiter='\t'):
        cluster[r['genome']] = r['cluster']
        especie[r['genome']] = r.get('gtdb_species', '')
    tipos = list(csv.DictReader(open(tipos_tsv), delimiter='\t'))
    print(f'>> {len(tipos)} tipos')

    tec = tecnologia([t['Type genome'] for t in tipos])

    linhas = []
    for t in tipos:
        g = t['Type genome']
        c = cluster.get(g, t['Cluster'])
        membros = [x for x, cc in cluster.items() if cc == c and x != g]
        fora = [x for x, cc in cluster.items() if cc != c]
        dentro = [ani[(g, m)] for m in membros if (g, m) in ani]
        pares_fora = [(ani[(g, x)], x) for x in fora if (g, x) in ani]
        if pares_fora:
            melhor, viz = max(pares_fora)
        else:
            melhor, viz = None, ''
        info = tec.get(g, {})
        txt = f"{info.get('tech','')} {info.get('method','')}"
        linhas.append({
            'Cluster': c,
            'Type genome': g,
            'Existing epithet': t.get('Existing epithet', ''),
            'Genomes in cluster': t.get('Genomes in cluster', ''),
            'Min intra-cluster ANI': round(min(dentro), 2) if dentro else
                ('single genome' if not membros else 'no pair above threshold'),
            'Nearest outside ANI': round(melhor, 2) if melhor else
                'no pair above threshold',
            'Nearest outside genome': viz,
            'Nearest outside cluster': cluster.get(viz, ''),
            'Nearest outside GTDB species': especie.get(viz, ''),
            'Sequencing technology (NCBI)': info.get('tech', ''),
            'Assembly method (NCBI)': info.get('method', ''),
            'Read type': classifica(txt),
        })

    linhas.sort(key=lambda d: d['Cluster'])
    with open(saida, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0].keys()), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(linhas)
    print(f'>> escrito {saida}')

    fora = [d['Nearest outside ANI'] for d in linhas
            if isinstance(d['Nearest outside ANI'], float)]
    sem = sum(1 for d in linhas if not isinstance(d['Nearest outside ANI'], float))
    print(f'\n>> ANI contra o vizinho mais proximo fora da especie: '
          f'{min(fora):.2f} a {max(fora):.2f}% (n={len(fora)})'
          if fora else '\n>> nenhum par externo medido')
    if sem:
        print(f'>> {sem} tipos sem nenhum par acima do limiar de triagem do skani')
    acima = [d for d in linhas if isinstance(d['Nearest outside ANI'], float)
             and d['Nearest outside ANI'] >= 95]
    if acima:
        print(f'\n   !! {len(acima)} tipos com vizinho EXTERNO acima de 95% de ANI '
              f'— conflito de delimitacao, confira:')
        for d in acima:
            print(f'      {d["Cluster"]} {d["Type genome"]} vs '
                  f'{d["Nearest outside genome"]} ({d["Nearest outside cluster"]}) '
                  f'{d["Nearest outside ANI"]}%')

    print('\n>> tecnologia dos genomas-tipo:')
    cont = {}
    for d in linhas:
        cont[d['Read type']] = cont.get(d['Read type'], 0) + 1
    for k, v in sorted(cont.items(), key=lambda t: -t[1]):
        print(f'   {k:14s} {v}')
    print('\n>> ANI minimo dentro do cluster abaixo de 95% indica cadeia de')
    print('   ligacao simples, nao especie coesa — confira esses no dDDH.')


if __name__ == '__main__':
    main()
