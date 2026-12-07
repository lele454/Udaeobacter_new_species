#!/usr/bin/env python3
"""05_fig_seqcode_conformity.py - Figure 3: reach of the nomenclature per clade,
and conformity of the type genomes with the recommendations of the SeqCode.

Usage:
    python3 05_fig_seqcode_conformity.py <species_clusters.tsv> <clades.tsv> \
                                         <TableS4_seqcode_compliance.tsv> \
                                         <neighbours.tsv> <output.png>

Panel a: per clade, the number of species-level clusters, how many hold a
high-quality genome (describable under the REQUIREMENTS of the code), and how
many type genomes meet all three RECOMMENDATIONS. A count of zero is drawn as a
stub, because an absent bar reads as absent data.

Panel b: the type genomes by number of recommendations met, stacked by
sequencing read type.

The figure carries no title, no number over a bar and no running text. The keys
remain because they identify the series; the caption lives in the manuscript.
"""
import csv
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

C_TOT, C_HQ, C_REC = '#c9ccd1', '#4878a8', '#143d66'
C_LONG, C_SHORT = '#2a7f62', '#d98c3f'


def main():
    if len(sys.argv) < 6:
        sys.exit(__doc__)
    clu_tsv, clados_tsv, conf_tsv, viz_tsv, saida = sys.argv[1:6]

    clado = {r['genoma'].strip(): r['clado'].strip()
             for r in csv.DictReader(open(clados_tsv), delimiter='\t')}
    por_cluster = {}
    for r in csv.DictReader(open(clu_tsv), delimiter='\t'):
        d = por_cluster.setdefault(r['cluster'], {'clados': set(), 'hq': 0})
        if clado.get(r['genome']):
            d['clados'].add(clado[r['genome']])
        if r['HQ'] == 'True':
            d['hq'] += 1

    conf = list(csv.DictReader(open(conf_tsv), delimiter='\t'))
    viz = {r['Type genome']: r for r in csv.DictReader(open(viz_tsv), delimiter='\t')}

    nomes = sorted({c for d in por_cluster.values() for c in d['clados']})
    clusters = [sum(1 for d in por_cluster.values() if d['clados'] == {c})
                for c in nomes]
    com_hq = [sum(1 for d in por_cluster.values()
                  if d['clados'] == {c} and d['hq']) for c in nomes]
    tres = [sum(1 for r in conf if r['Clade'] == c
                and r['Recommendations met (of 3)'] == '3') for c in nomes]
    mistos = sum(1 for d in por_cluster.values() if len(d['clados']) > 1)
    if mistos:
        print(f'   !! {mistos} clusters com genomas de mais de um clado, '
              f'fora da contagem por clado')

    rec = ['0', '1', '2', '3']
    longa, curta, outra = [], [], 0
    for k in rec:
        l = c = 0
        for r in conf:
            if r['Recommendations met (of 3)'] != k:
                continue
            t = viz.get(r['Type genome'], {}).get('Read type', '')
            if t == 'long read':
                l += 1
            elif t == 'short read':
                c += 1
            else:
                outra += 1
        longa.append(l)
        curta.append(c)
    if outra:
        print(f'   !! {outra} tipos sem tecnologia determinada, fora do painel b')

    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.2, 2.9),
                                   gridspec_kw={'width_ratios': [1.35, 1]})
    y = np.arange(len(nomes))[::-1]
    h = 0.26
    for off, vals, cor in ((h, clusters, C_TOT), (0, com_hq, C_HQ),
                           (-h, tres, C_REC)):
        axa.barh(y + off, vals, height=h, color=cor)
        for yi, v in zip(y + off, vals):
            if v == 0:
                axa.plot([max(clusters) * 0.002], [yi], marker='|', ms=4,
                         mew=1.1, color=cor)
    axa.set_yticks(y)
    axa.set_yticklabels(nomes)
    axa.set_xlabel('Species-level clusters, or their type genomes')
    axa.set_ylabel('Clade')
    axa.set_xlim(0, max(clusters) * 1.07)
    axa.margins(y=0.04)

    x = np.arange(len(rec))
    axb.bar(x, curta, width=0.62, color=C_SHORT)
    axb.bar(x, longa, width=0.62, bottom=curta, color=C_LONG)
    axb.set_xticks(x)
    axb.set_xticklabels(rec)
    axb.set_xlabel('Recommendations of the code met')
    axb.set_ylabel('Type genomes')
    axb.set_ylim(0, max(a + b for a, b in zip(longa, curta)) * 1.34)
    axb.margins(x=0.08)
    axb.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))

    axa.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=k)
                        for k in (C_TOT, C_HQ, C_REC)],
               labels=['all clusters', 'with a high-quality genome',
                       'type meets all three recommendations'],
               loc='lower right', bbox_to_anchor=(1.0, 0.04), frameon=False,
               fontsize=7.5, handlelength=1.1, handleheight=0.9,
               labelspacing=0.55, borderaxespad=0.3)
    axb.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=k)
                        for k in (C_SHORT, C_LONG)],
               labels=['short-read assembly', 'long-read assembly'],
               loc='upper right', frameon=False,
               handlelength=1.1, handleheight=0.9, labelspacing=0.5,
               borderaxespad=0.4)
    for ax, letra in ((axa, 'a'), (axb, 'b')):
        for lado in ('top', 'right'):
            ax.spines[lado].set_visible(False)
        ax.tick_params(direction='out')
        ax.text(-0.10 if letra == 'a' else -0.16, 1.02, letra, weight='bold',
                transform=ax.transAxes, va='bottom', ha='left', fontsize=10)
    fig.tight_layout()
    fig.savefig(saida, dpi=400, bbox_inches='tight')
    print(f'>> escrito {saida}')
    print(f'>> painel a: {sum(clusters)} clusters, {sum(com_hq)} com HQ, '
          f'{sum(tres)} tipos com as tres recomendacoes')
    print(f'>> painel b: {sum(longa)} leitura longa + {sum(curta)} leitura curta '
          f'= {sum(longa) + sum(curta)} tipos')


if __name__ == '__main__':
    main()
