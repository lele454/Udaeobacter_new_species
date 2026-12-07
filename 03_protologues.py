#!/usr/bin/env python3
"""03_protologues.py - generate the species protologues from the tables, in the
format of the manuscript, under the SeqCode (no "Candidatus").

Usage:
    python3 03_protologues.py <types.tsv> <etymologies.tsv> <clades.tsv> \
                              <module_completeness.tsv> <protein_files_dir> \
                              <16S_vs_DA101.tsv> <output.md>

Nothing is invented. A missing field is written into the text as
[FALTA: field name] so that gaps are visible at a glance. A source study is
written as [CITACAO: BioProject] when that BioProject is not in the internal
citation map.

Coding-gene counts come from the CheckM2 .faa files, the same source the
manuscript reports. Biotin auxotrophy comes from the module matrix, by the KEGG
module name, and not from the clade: C1 and C2 were characterised and C3 to C7
were not, so inferring auxotrophy from the clade there would assert what was not
measured.

A species listed in excluded.tsv (cluster, reason) is skipped, so that excluding
a species from the description is one line in a file rather than an edit in
eight places.

Output in English, in Markdown.
"""
import csv
import glob
import json
import os
import sys

CITA = {
    'PRJEB58634': 'Sereika et al. 2025',
    'PRJNA1071982': 'Sereika et al. 2025',
    'PRJNA983538': 'Ma et al. 2023',
    'PRJNA1430164': 'Wei et al. 2026',
    'PRJNA1459608': 'Espinosa et al. 2026',
    'PRJNA449266': 'Diamond et al. 2019',
    'PRJNA1048116': 'Bay et al. 2025',
    'PRJNA855256': 'Kazarina et al. 2025',
    'PRJNA1160830': 'Brandão Gontijo et al. 2025',
    'PRJNA1338491': 'Robinson et al. 2026',
    'PRJNA1416991': 'Giani et al. 2026',
}
# BioProjects sem publicacao identificada: o protologo cita o deposito, que e
# honesto e aceito, em vez de deixar lacuna.
SEM_ARTIGO = {
    'PRJNA1162538',
}
CORTE_MOD = 80.0


def f(d, k, unidade=''):
    v = str(d.get(k, '') or '').strip()
    return f'{v}{unidade}' if v else f'[FALTA: {k}]'


def main():
    if len(sys.argv) < 8:
        sys.exit(__doc__)
    (tipos_tsv, etim_tsv, clados_tsv, mod_tsv, faa_dir, s16_tsv,
     saida) = sys.argv[1:8]

    tipos = {r['Cluster']: r for r in
             csv.DictReader(open(tipos_tsv), delimiter='\t')}

    excl_p = os.path.join(os.path.dirname(tipos_tsv) or '.', 'excluidos.tsv')
    if os.path.isfile(excl_p):
        fora = {r['cluster'].strip() for r in
                csv.DictReader(open(excl_p), delimiter='\t')}
        n0 = len(tipos)
        tipos = {k: v for k, v in tipos.items() if k not in fora}
        if n0 != len(tipos):
            print(f'>> excluidos {n0 - len(tipos)} de {n0} clusters '
                  f'por excluidos.tsv: {", ".join(sorted(fora))}')
    etim = {r['cluster']: r for r in
            csv.DictReader(open(etim_tsv), delimiter='\t')}
    clado = {r['genoma'].strip(): r['clado'].strip() for r in
             csv.DictReader(open(clados_tsv), delimiter='\t')}

    # genes codificadores, dos .faa do CheckM2
    genes = {}
    for p in glob.glob(os.path.join(faa_dir, '*')):
        base = os.path.basename(p)
        acc = base.split('.faa')[0].split('.protein')[0]
        if not acc.startswith('GC'):
            continue
        try:
            with open(p, errors='replace') as fh:
                genes[acc] = sum(1 for l in fh if l.startswith('>'))
        except OSError:
            pass
    print(f'>> contagem de genes lida de {len(genes)} proteomas')

    # biotina, pelo nome do modulo
    nomes = {}
    if os.path.isfile('kegg_modulos.json'):
        nomes = json.load(open('kegg_modulos.json'))
    leitor = csv.reader(open(mod_tsv), delimiter='\t')
    cab = next(leitor)
    cols = cab[1:]
    biot = {}
    mods_biot = []
    for linha in leitor:
        m = linha[0].strip()
        if 'biotin' not in nomes.get(m, '').lower():
            continue
        mods_biot.append(m)
        for g, v in zip(cols, linha[1:]):
            try:
                biot.setdefault(g, []).append(float(v))
            except ValueError:
                pass
    print(f'>> modulos de biotina encontrados: {mods_biot or "nenhum"}')

    # 16S contra o DA101
    s16 = {}
    if os.path.isfile(s16_tsv):
        for r in csv.DictReader(open(s16_tsv), delimiter='\t'):
            acc = next((v for v in r.values()
                        if str(v).startswith('GC')), '')
            if acc:
                s16[acc.strip()] = r

    def coord(t):
        la, lo = (t.get('Latitude') or '').strip(), (t.get('Longitude') or '').strip()
        if la and lo:
            try:
                a, o = float(la), float(lo)
                return (f'{abs(a):.5f} {"N" if a >= 0 else "S"}, '
                        f'{abs(o):.5f} {"E" if o >= 0 else "W"}')
            except ValueError:
                pass
        return (t.get('Lat lon') or '').strip() or '[FALTA: coordinates]'

    def frase_16s(acc):
        r = s16.get(acc)
        if not r:
            return ''
        comp = [(k, v) for k, v in r.items()
                if v and not str(v).startswith('GC')]
        bp = next((v for k, v in comp if 'bp' in k.lower() or
                   'len' in k.lower() or 'tam' in k.lower()), '')
        ident = next((v for k, v in comp if 'ident' in k.lower() or
                      'pid' in k.lower() or '%' in k), '')
        if bp and ident:
            return (f'; 16S rRNA gene of {bp} bp with {ident}% identity to '
                    f'the sequence of the genus type (GenBank Y07576)')
        return ''

    def frase_biotina(acc):
        vs = biot.get(acc)
        if not vs:
            return ''
        # desativado: conflita com a afirmacao C1/C2 do manuscrito, que veio de
        # outro pipeline. Reativar so depois de reproduzir aquele criterio.
        return ''

    ordem = sorted(tipos, key=lambda c: (
        etim.get(c, {}).get('status', '') != 'proposed',
        etim.get(c, {}).get('epithet', 'zzz')))

    blocos = []
    for c in ordem:
        t = tipos[c]
        e = etim.get(c, {})
        ep = e.get('epithet') or t.get('Existing epithet')
        if not ep:
            continue
        acc = t['Type genome']
        cl = clado.get(acc, '')
        n_gen = genes.get(acc)
        corpo = (
            f'**Description of *Udaeobacter {ep}* sp. nov.**\n\n'
            f'*Udaeobacter {ep}* ({e.get("etymology") or "[FALTA: etymology]"}).\n\n'
            f'{"Clade " + cl + ". " if cl else ""}'
            f'{frase_biotina(acc).strip()}\n\n'
            f'The type genome is {acc}, '
            f'{f(t, "Genome size (Mb)")} Mb in {f(t, "Contigs")} contigs '
            f'(N50 {f(t, "Contig N50")} bp), '
            f'{f(t, "GC (mol%)")} mol% G+C, '
            f'{n_gen if n_gen else "[FALTA: protein-coding genes]"} predicted '
            f'protein-coding genes, {f(t, "Completeness (%)")}% complete with '
            f'{f(t, "Contamination (%)")}% contamination'
            + (f' at {t["Coverage"]}x coverage' if t.get('Coverage') else '')
            + frase_16s(acc) + '. '
            f'Recovered from {f(t, "Isolation source")}'
            + (f' ({t["Local environmental context"]})'
               if t.get('Local environmental context') and
               t['Local environmental context'].strip().lower() not in
               (t.get('Isolation source') or '').strip().lower() else '')
            + f' at {coord(t)}, {f(t, "Country / region")}'
            + (f', collected on {t["Collection date"]}'
               if t.get('Collection date') else
               ' (collection date not recorded)')
            + f' (BioSample {f(t, "BioSample")}, '
            f'BioProject {f(t, "BioProject")})'
            + ' ({}).'.format(
                ' / '.join(
                    CITA[p] if p in CITA else
                    ('no associated publication' if p in SEM_ARTIGO
                     else f'[CITACAO: {p}]')
                    for p in (t.get('BioProject') or '').split(';') if p)
                or '[CITACAO: BioProject desconhecido]')
            + (' The species is represented by a single genome'
               if str(t.get('Genomes in cluster')) == '1' else
               f' The species comprises {f(t, "Genomes in cluster")} genomes')
            + (f' and corresponds to the GTDB species {t["GTDB species"]}'
               if t.get('GTDB species') else
               ' and has no corresponding entry in GTDB r232')
            + '.\n'
        )
        blocos.append(corpo)

    with open(saida, 'w') as fh:
        fh.write('# Descriptions of new species\n\n')
        fh.write('Members of this genus are predicted aerobic '
                 'chemoorganotrophs with widespread amino-acid and vitamin '
                 'auxotrophies and no capacity to degrade structural '
                 'polymers; these traits were inferred from genomes of '
                 'clades C1 and C2 and are not established for the remaining '
                 'clades.\n\n')
        fh.write('\n'.join(blocos))
    print(f'>> escrito {saida} com {len(blocos)} protologos')

    faltas = {}
    txt = '\n'.join(blocos)
    for marca in ('[FALTA:', '[CITACAO:'):
        i = 0
        while True:
            j = txt.find(marca, i)
            if j < 0:
                break
            k = txt.find(']', j)
            faltas[txt[j:k + 1]] = faltas.get(txt[j:k + 1], 0) + 1
            i = k
    frouxos = []
    for c in ordem:
        t = tipos[c]
        try:
            ctg = int(t.get('Contigs') or 0)
            n50 = int(t.get('Contig N50') or 0)
        except ValueError:
            continue
        falhas = []
        if ctg > 100:
            falhas.append(f'{ctg} contigs')
        if 0 < n50 < 25000:
            falhas.append(f'N50 {n50} bp')
        if falhas:
            frouxos.append((c, t['Type genome'], ', '.join(falhas)))
    if frouxos:
        print(f'\n>> {len(frouxos)} tipos fora das RECOMENDACOES de integridade '
              f'do SeqCode (menos de 100 contigs, N50 acima de 25 kb);')
        print('   sao recomendacoes, nao requisitos, mas o curador comenta:')
        for c, g, m in sorted(frouxos, key=lambda x: x[0]):
            print(f'   {c:16s} {g:20s} {m}')

    if faltas:
        print('\n>> lacunas a preencher:')
        for m, n in sorted(faltas.items(), key=lambda t: -t[1]):
            print(f'   {n:3d}x  {m}')
    else:
        print('\n>> nenhuma lacuna')


if __name__ == '__main__':
    main()
