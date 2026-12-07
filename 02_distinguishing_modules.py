#!/usr/bin/env python3
"""02_distinguishing_modules.py - find what distinguishes each type genome
functionally, so that an epithet can rest on a genomic difference rather than on
a habitat copied from its sister species.

Usage:
    python3 02_distinguishing_modules.py <module_completeness.tsv> <types.tsv> \
                                         <clades.tsv> <output.tsv> [cutoff]

    [cutoff]  module completeness counted as "complete"; default 80

For each type genome it looks for:
  - modules complete in it and in no other high-quality genome   (uniquely present)
  - modules complete in all the others and incomplete in it      (uniquely absent)
  - modules complete in it and in at most three others           (nearly unique)

Module names are fetched from KEGG (rest.kegg.jp) and cached locally.

A caveat that matters when reading the output: these are MAGs of 90 to 97%
completeness. A module complete in exactly one genome of the set may be a real
finding, or may be the others having lost a part in assembly. That is still
enough to anchor an epithet, provided the sentence says what the data says - "the
only type genome in which module X is complete" is a statement about the table,
not about the biology of the organism. Do not write "able to synthesise X" from
this without inspecting the genes one by one.
"""
import csv
import json
import os
import sys
import urllib.request

KEGG = 'https://rest.kegg.jp/list/module'


def nomes_modulos(cache='kegg_modulos.json'):
    if os.path.isfile(cache):
        try:
            return json.load(open(cache))
        except json.JSONDecodeError:
            pass
    try:
        with urllib.request.urlopen(KEGG, timeout=60) as fh:
            txt = fh.read().decode('utf-8', 'replace')
    except Exception as e:
        print(f'   !! nao consegui buscar nomes de modulo no KEGG ({type(e).__name__});'
              f' a saida sai so com acessos')
        return {}
    d = {}
    for linha in txt.splitlines():
        p = linha.split('\t')
        if len(p) >= 2:
            d[p[0].strip().replace('md:', '')] = p[1].strip()
    json.dump(d, open(cache, 'w'))
    print(f'>> nomes de modulo do KEGG: {len(d)} (cache em {cache})')
    return d


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    mod_tsv, tipos_tsv, clados_tsv, saida = sys.argv[1:5]
    corte = float(sys.argv[5]) if len(sys.argv) > 5 else 80.0

    leitor = csv.reader(open(mod_tsv), delimiter='\t')
    cab = next(leitor)
    genomas = cab[1:]
    mat = {}
    for linha in leitor:
        if not linha or not linha[0].strip():
            continue
        vals = {}
        for g, v in zip(genomas, linha[1:]):
            try:
                vals[g] = float(v)
            except ValueError:
                vals[g] = None
        mat[linha[0].strip()] = vals
    print(f'>> {len(mat)} modulos x {len(genomas)} genomas')

    tipos = list(csv.DictReader(open(tipos_tsv), delimiter='\t'))
    alvo = [t for t in tipos if not t.get('Existing epithet')]
    print(f'>> {len(tipos)} tipos, {len(alvo)} sem epiteto')

    clado = {}
    for r in csv.DictReader(open(clados_tsv), delimiter='\t'):
        clado[r['genoma'].strip()] = r['clado'].strip()

    nomes = nomes_modulos()

    def completo(v):
        return v is not None and v >= corte

    linhas = []
    for t in alvo:
        g = t['Type genome']
        if g not in genomas:
            print(f'   !! {g} nao esta na matriz de modulos')
            linhas.append({'Cluster': t['Cluster'], 'Type genome': g,
                           'Clade': clado.get(g, ''), 'Unique present': '',
                           'Unique absent': '', 'Nearly unique present': '',
                           'Note': 'type genome absent from module matrix'})
            continue
        outros = [x for x in genomas if x != g]
        un_pres, un_aus, quase = [], [], []
        for m, vals in mat.items():
            vg = vals.get(g)
            n_out = sum(1 for o in outros if completo(vals.get(o)))
            if completo(vg) and n_out == 0:
                un_pres.append(m)
            elif completo(vg) and n_out <= 3:
                quase.append((m, n_out))
            if (not completo(vg)) and vg is not None and \
                    n_out == len([o for o in outros if vals.get(o) is not None]):
                un_aus.append(m)

        def rotula(ms):
            return '; '.join(f'{m} {nomes.get(m, "")}'.strip() for m in ms)

        linhas.append({
            'Cluster': t['Cluster'],
            'Type genome': g,
            'Clade': clado.get(g, ''),
            'Genome size (Mb)': t.get('Genome size (Mb)', ''),
            'Unique present': rotula(un_pres),
            'Unique absent': rotula(un_aus),
            'Nearly unique present': '; '.join(
                f'{m} ({n} others) {nomes.get(m, "")}'.strip() for m, n in quase),
            'Note': '',
        })

    campos = list(linhas[0].keys())
    with open(saida, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(linhas)
    print(f'>> escrito {saida}')

    print(f'\n{"cluster":16s} {"clado":6s} {"Mb":>5s}  distincao')
    for d in linhas:
        dist = d['Unique present'] or d['Unique absent'] or \
            d['Nearly unique present'] or '(nenhuma)'
        print(f'{d["Cluster"][:16]:16s} {d["Clade"]:6s} '
              f'{str(d.get("Genome size (Mb)","")):>5s}  {dist[:110]}')

    print(f'\n>> "unico presente" = completo nele e em nenhum dos outros 47.')
    print('>> "unica ausencia" = incompleto nele e completo em todos os demais.')
    print('>> com MAGs de 90 a 97%, modulo completo em exatamente um genoma pode')
    print('   ser achado ou pode ser perda de montagem nos outros: a frase do')
    print('   protologo deve dizer o que a tabela diz, nao inferir fisiologia.')


if __name__ == '__main__':
    main()
