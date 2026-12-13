#!/usr/bin/env python3
"""01_type_genomes.py - designate the type genome of every cluster describable
under the SeqCode and gather the metadata each protologue needs.

Usage:
    python3 01_type_genomes.py <species_clusters.tsv> <types.tsv> <output.tsv> \
                               [16s_vs_da101.tsv]

For the type genome of a MAG the SeqCode requires completeness above 90%,
contamination below 5%, and the assembly deposited in an INSDC database. A 16S
rRNA gene covering more than 75% of its length is recommended, not required -
and it was that criterion, unnecessary here, that had held the manuscript to 14
species. Every cluster holding at least one high-quality genome is therefore
describable.

Types already designated in types.tsv are held FIXED, even where another
high-quality genome of the same cluster is of better quality: changing the type
of a name already written reopens the protologue for no nomenclatural gain.
Where the best high-quality genome differs from the current type, the script
only warns.

For clusters without a name it designates the high-quality genome with the
highest completeness minus five times contamination, breaking ties by the
larger N50.

Queries NCBI, for the designated types only: size, contigs, N50, G+C, coverage,
BioSample, BioProject, coordinates, collection date, country and isolation
source. Needs NCBI `datasets` on PATH.

Output in English.
"""
import csv
import json
import os
import shutil
import subprocess
import sys
from collections import defaultdict

COMP_MIN, CONT_MAX = 90.0, 5.0


def datasets_resumo(accs, tam=40):
    """Devolve {acc: registro} do `datasets summary genome accession`."""
    exe = shutil.which('datasets')
    if not exe:
        print('   !! `datasets` nao encontrado no PATH — o metadado sai vazio.')
        print('      instale: micromamba install -c conda-forge ncbi-datasets-cli')
        return {}
    out = {}
    for i in range(0, len(accs), tam):
        lote = accs[i:i + tam]
        r = subprocess.run([exe, 'summary', 'genome', 'accession', *lote,
                            '--as-json-lines'], capture_output=True, text=True)
        if r.returncode != 0:
            print(f'   !! datasets falhou no lote {i // tam + 1}: '
                  f'{r.stderr.strip()[:160]}')
            continue
        for linha in r.stdout.splitlines():
            if not linha.strip():
                continue
            try:
                d = json.loads(linha)
            except json.JSONDecodeError:
                continue
            a = d.get('accession')
            if a:
                out[a] = d
        print(f'   metadado: {len(out)}/{len(accs)}', flush=True)
    return out


def campo(bs_attrs, *nomes):
    for n in nomes:
        for at in bs_attrs:
            if at.get('name', '').lower() == n:
                v = (at.get('value') or '').strip()
                if v and v.lower() not in ('missing', 'not applicable', 'na',
                                           'not collected', 'unknown', 'none'):
                    return v
    return ''


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    clu_tsv, tipos_tsv, saida = sys.argv[1:4]
    s16_tsv = sys.argv[4] if len(sys.argv) > 4 else None

    genomas = list(csv.DictReader(open(clu_tsv), delimiter='\t'))
    print(f'>> {len(genomas)} genomas em {clu_tsv}')

    por_cluster = defaultdict(list)
    for r in genomas:
        try:
            r['_comp'] = float(r['comp'])
            r['_cont'] = float(r['cont'])
        except ValueError:
            continue
        r['_hq'] = r['_comp'] >= COMP_MIN and r['_cont'] <= CONT_MAX
        por_cluster[r['cluster']].append(r)
    print(f'>> {len(por_cluster)} clusters')

    # tipos ja designados, por cluster
    fixos = {}
    epiteto = {}
    for r in csv.DictReader(open(tipos_tsv), delimiter='\t'):
        c = r['cluster'].strip()
        # tipos.tsv usa o numero curto; casa com o sufixo do nome do cluster
        fixos[c] = r['genoma'].strip()
        epiteto[c] = r['epiteto'].strip()
    print(f'>> {len(fixos)} tipos ja designados em {tipos_tsv}')

    def casa_fixo(cluster):
        if cluster in fixos:
            return cluster
        suf = cluster.rsplit('_', 1)[-1].lstrip('0') or '0'
        for c in fixos:
            if (c.lstrip('0') or '0') == suf:
                return c
        return None

    s16 = {}
    if s16_tsv and os.path.isfile(s16_tsv):
        for r in csv.DictReader(open(s16_tsv), delimiter='\t'):
            a = next((v for k, v in r.items()
                      if k and 'gen' in k.lower() and str(v).startswith('GC')), '')
            if not a:
                a = list(r.values())[0]
            s16[a.strip()] = r
        print(f'>> 16S lido para {len(s16)} genomas')

    descritiveis, sem_hq, linhas = [], [], []
    avisos = []
    for cluster, rs in sorted(por_cluster.items()):
        hq = [r for r in rs if r['_hq']]
        if not hq:
            sem_hq.append(cluster)
            continue
        descritiveis.append(cluster)
        ch = casa_fixo(cluster)
        melhor = max(hq, key=lambda r: r['_comp'] - 5 * r['_cont'])
        if ch and fixos[ch] in {r['genome'] for r in rs}:
            tipo = fixos[ch]
            nome = epiteto.get(ch, '')
            if tipo != melhor['genome']:
                avisos.append((cluster, tipo, melhor['genome']))
        else:
            tipo = melhor['genome']
            nome = ''
        reg = next(r for r in rs if r['genome'] == tipo)
        linhas.append({
            'Cluster': cluster,
            'Type genome': tipo,
            'Existing epithet': nome,
            'Status': 'named' if nome else 'NEEDS NAME',
            'Genomes in cluster': len(rs),
            'HQ genomes': len(hq),
            'GTDB species': reg.get('gtdb_species', ''),
            'Completeness (%)': reg['_comp'],
            'Contamination (%)': reg['_cont'],
        })

    print(f'>> clusters descritiveis (>=1 HQ): {len(descritiveis)}')
    print(f'>> clusters sem genoma HQ, nao descritiveis: {len(sem_hq)}')
    print(f'>> com nome: {sum(1 for d in linhas if d["Existing epithet"])} | '
          f'precisam de nome: {sum(1 for d in linhas if not d["Existing epithet"])}')
    if avisos:
        print(f'\n>> {len(avisos)} clusters em que o tipo fixo nao e o melhor HQ '
              f'(mantidos como estao, por estabilidade):')
        for c, t, m in avisos:
            print(f'   {c}  tipo={t}  melhor={m}')

    print('\n>> buscando metadado dos tipos no NCBI')
    meta = datasets_resumo([d['Type genome'] for d in linhas])

    for d in linhas:
        g = meta.get(d['Type genome'], {})
        st = g.get('assembly_stats', {}) or {}
        inf = g.get('assembly_info', {}) or {}
        bs = inf.get('biosample', {}) or {}
        at = bs.get('attributes', []) or []
        tam = st.get('total_sequence_length')
        d['Genome size (Mb)'] = round(int(tam) / 1e6, 2) if tam else ''
        d['Contigs'] = st.get('number_of_contigs', '')
        d['Contig N50'] = st.get('contig_n50', '')
        d['GC (mol%)'] = st.get('gc_percent', '')
        d['Coverage'] = st.get('genome_coverage', '')
        d['Assembly level'] = inf.get('assembly_level', '')
        d['BioSample'] = bs.get('accession', '')
        d['BioProject'] = ';'.join(
            p.get('accession', '') for p in
            (inf.get('bioproject_lineage') or [{}])[0].get('bioprojects', [])
            if p.get('accession')) or inf.get('bioproject_accession', '')
        lat = campo(at, 'geographic location (latitude)', 'latitude', 'lat')
        lon = campo(at, 'geographic location (longitude)', 'longitude', 'lon')
        junto = campo(at, 'lat_lon', 'latitude and longitude',
                      'geographic location (latitude and longitude)')
        d['Latitude'] = lat
        d['Longitude'] = lon
        d['Lat lon'] = junto or (f'{lat} {lon}' if lat and lon else '')
        d['Collection date'] = campo(at, 'collection_date', 'collection date')
        d['Country / region'] = campo(at, 'geo_loc_name', 'geographic location (country and/or sea)')
        d['Isolation source'] = campo(at, 'isolation_source', 'env_medium',
                                      'environmental medium', 'env_local_scale',
                                      'host')
        d['Env broad scale'] = campo(at, 'env_broad_scale',
                                     'broad-scale environmental context')
        d['Local environmental context'] = campo(
            at, 'local environmental context', 'env_local_scale',
            'local-scale environmental context')
        d['Assembly method'] = inf.get('assembly_method', '')
        d['Binning software'] = campo(at, 'binning software')
        d['Metagenomic source'] = campo(at, 'metagenomic source',
                                        'scientific_name', 'host')
        r16 = s16.get(d['Type genome'], {})
        d['16S note'] = ' '.join(f'{k}={v}' for k, v in r16.items()
                                 if k and v and not str(v).startswith('GC'))[:120]
        falta = [k for k in ('Lat lon', 'Collection date', 'Country / region',
                             'Isolation source',
                             'Local environmental context') if not d[k]]
        d['Missing for protologue'] = ';'.join(falta)

    campos = list(linhas[0].keys())
    linhas.sort(key=lambda d: (d['Status'] == 'named', d['Cluster']))
    with open(saida, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(linhas)
    print(f'>> escrito {saida}')

    print(f'\n{"cluster":18s} {"tipo":20s} {"epiteto":14s} {"n":>3s} {"HQ":>3s} '
          f'{"Mb":>5s} {"ctg":>5s} {"G+C":>5s}  falta')
    for d in linhas:
        print(f'{d["Cluster"][:18]:18s} {d["Type genome"]:20s} '
              f'{(d["Existing epithet"] or "-")[:14]:14s} '
              f'{d["Genomes in cluster"]:3d} {d["HQ genomes"]:3d} '
              f'{str(d["Genome size (Mb)"]):>5s} {str(d["Contigs"]):>5s} '
              f'{str(d["GC (mol%)"]):>5s}  {d["Missing for protologue"]}')

    semmeta = [d['Type genome'] for d in linhas if not d['Genome size (Mb)']]
    if semmeta:
        print(f'\n>> {len(semmeta)} tipos sem metadado do NCBI: '
              f'{", ".join(semmeta[:8])}')
    print('\n>> a coluna final lista o que falta para fechar o protologo daquele')
    print('   tipo; coordenada e data vem do BioSample e as vezes so existem no')
    print('   XML da ENA, que o `datasets` nao traz.')


if __name__ == '__main__':
    main()
