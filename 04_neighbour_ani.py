#!/usr/bin/env python3
"""04_neighbour_ani.py - nearest-neighbour ANI and sequencing technology of each
type genome. Reads the skani PAIR LIST (Ref_file, Query_file, ANI, ...), not a
matrix. This is the variant used for the manuscript.

Usage:
    python3 04_neighbour_ani.py <skani_pairs.tsv> <species_clusters.tsv> \
                                <types40.tsv> <output.tsv>

Per type genome it returns the minimum ANI within the cluster, the nearest
neighbour outside the cluster among the genomes IN the cluster table, and the
sequencing technology from NCBI.

It separates a third case that matters: a neighbour above 95% ANI that is NOT in
the cluster table. That means the type is conspecific with something outside the
analysed set - either one of the genomes reassigned to another genus, or a
genome that ought to be in the set and is not.

The skani list is sparse: a missing pair fell below the tool's screening
threshold, which is absence of measurement and not an ANI of zero.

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


def acc_de(caminho):
    b = os.path.basename((caminho or '').strip())
    for suf in ('.fna.gz', '.fna', '.fa.gz', '.fa', '.fasta'):
        if b.endswith(suf):
            return b[:-len(suf)]
    return b


def le_pares(p):
    d = {}
    with open(p, errors='replace') as fh:
        leitor = csv.DictReader(fh, delimiter='\t')
        campos = leitor.fieldnames or []
        if 'ANI' not in campos:
            sys.exit(f'coluna ANI ausente em {p}; cabecalho: {campos}')
        n = 0
        for r in leitor:
            a, b = acc_de(r.get('Ref_file')), acc_de(r.get('Query_file'))
            try:
                x = float(r['ANI'])
            except (TypeError, ValueError):
                continue
            if not a or not b or a == b:
                continue
            n += 1
            if d.get((a, b), 0) < x:
                d[(a, b)] = x
                d[(b, a)] = x
    gs = {g for par in d for g in par}
    print(f'>> {n} pares lidos, {len(gs)} genomas distintos')
    return d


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
                g = json.loads(linha)
            except json.JSONDecodeError:
                continue
            inf = g.get('assembly_info', {}) or {}
            out[g.get('accession')] = {'method': inf.get('assembly_method', ''),
                                       'tech': inf.get('sequencing_tech', '')}
    print(f'>> tecnologia: {len(out)}/{len(accs)}')
    return out


def classifica(txt):
    t = (txt or '').lower()
    l, c = any(k in t for k in LONGA), any(k in t for k in CURTA)
    return ('hybrid' if l and c else 'long read' if l
            else 'short read' if c else 'undetermined')


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    pares_tsv, clu_tsv, tipos_tsv, saida = sys.argv[1:5]

    ani = le_pares(pares_tsv)
    cluster, especie = {}, {}
    for r in csv.DictReader(open(clu_tsv), delimiter='\t'):
        cluster[r['genome']] = r['cluster']
        especie[r['genome']] = r.get('gtdb_species', '')
    print(f'>> {len(cluster)} genomas na tabela de clusters')
    tipos = list(csv.DictReader(open(tipos_tsv), delimiter='\t'))

    tec = tecnologia([t['Type genome'] for t in tipos])

    linhas, estranhos = [], []
    for t in tipos:
        g = t['Type genome']
        c = cluster.get(g, t['Cluster'])
        dentro, fora, de_fora_do_conjunto = [], [], []
        for (x, y), v in ani.items():
            if x != g:
                continue
            if y not in cluster:
                de_fora_do_conjunto.append((v, y))
            elif cluster[y] == c:
                dentro.append(v)
            else:
                fora.append((v, y))
        melhor, viz = max(fora) if fora else (None, '')
        for v, y in de_fora_do_conjunto:
            if v >= 95:
                estranhos.append((c, g, y, round(v, 2)))
        info = tec.get(g, {})
        n_memb = sum(1 for x, cc in cluster.items() if cc == c and x != g)
        linhas.append({
            'Cluster': c, 'Type genome': g,
            'Existing epithet': t.get('Existing epithet', ''),
            'Genomes in cluster': t.get('Genomes in cluster', ''),
            'Min intra-cluster ANI': round(min(dentro), 2) if dentro else
                ('single genome' if not n_memb else 'no pair above threshold'),
            'Nearest outside ANI': round(melhor, 2) if melhor else
                'no pair above threshold',
            'Nearest outside genome': viz,
            'Nearest outside cluster': cluster.get(viz, ''),
            'Nearest outside GTDB species': especie.get(viz, ''),
            'Sequencing technology (NCBI)': info.get('tech', ''),
            'Assembly method (NCBI)': info.get('method', ''),
            'Read type': classifica(f"{info.get('tech','')} {info.get('method','')}"),
        })

    linhas.sort(key=lambda d: d['Cluster'])
    with open(saida, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas[0].keys()), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(linhas)
    print(f'>> escrito {saida}')

    f = [d['Nearest outside ANI'] for d in linhas
         if isinstance(d['Nearest outside ANI'], float)]
    sem = len(linhas) - len(f)
    if f:
        print(f'\n>> ANI contra o vizinho mais proximo fora da especie: '
              f'{min(f):.2f} a {max(f):.2f}% (n={len(f)})')
    if sem:
        print(f'>> {sem} tipos sem par externo acima do limiar de triagem')

    conf = [d for d in linhas if isinstance(d['Nearest outside ANI'], float)
            and d['Nearest outside ANI'] >= 95]
    if conf:
        print(f'\n   !! {len(conf)} tipos com vizinho externo acima de 95%:')
        for d in conf:
            print(f'      {d["Cluster"]} {d["Type genome"]} vs '
                  f'{d["Nearest outside genome"]} ({d["Nearest outside cluster"]}) '
                  f'{d["Nearest outside ANI"]}%')
    else:
        print('\n>> nenhum tipo com vizinho externo acima de 95%: '
              'delimitacao coerente')

    cadeia = [d for d in linhas if isinstance(d['Min intra-cluster ANI'], float)
              and d['Min intra-cluster ANI'] < 95]
    if cadeia:
        print(f'\n   !! {len(cadeia)} clusters com ANI interno abaixo de 95% '
              f'(cadeia de ligacao simples, nao especie coesa):')
        for d in cadeia:
            print(f'      {d["Cluster"]} min {d["Min intra-cluster ANI"]}%')

    if estranhos:
        print(f'\n   !! {len(estranhos)} tipos conspecificos (>=95%) de genoma '
              f'FORA da tabela de clusters:')
        for c, g, y, v in estranhos:
            print(f'      {c} {g} vs {y} (fora do conjunto) {v}%')

    print('\n>> tecnologia x recomendacoes:')
    cont = {}
    for d in linhas:
        cont[d['Read type']] = cont.get(d['Read type'], 0) + 1
    for k, v in sorted(cont.items(), key=lambda t: -t[1]):
        print(f'   {k:14s} {v}')


if __name__ == '__main__':
    main()
