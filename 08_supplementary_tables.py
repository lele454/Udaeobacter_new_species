#!/usr/bin/env python3
"""08_supplementary_tables.py - rebuild the four supplementary tables from the
primary sources, applying the species exclusion list.

Usage:
    python3 08_supplementary_tables.py --base <work_dir> --pan <analysis_dir> [--write]

    --base   directory holding types.tsv, etymologies.tsv, neighbours.tsv,
             type_material.tsv, excluded.tsv and the tables/ subdirectory
    --pan    directory holding the upstream analysis outputs (quality tables,
             species clusters, 16S BLAST output, GToTree summary)
    --write  write the tables; without it the script only compares with the
             tables already present and reports the differences

Both directories may also be given as the environment variables UDAEO_BASE and
UDAEO_PAN.

Writing is guarded on purpose: a dry run prints what would enter and leave each
table, keyed by accession or species, so that a change in an upstream file
cannot silently alter a supplementary table.
"""
import csv, os, re, shutil, sys
from collections import defaultdict

def _dir(flag, env, rotulo):
    """Directory from --flag, then from the environment, else the current one."""
    if flag in sys.argv:
        d = sys.argv[sys.argv.index(flag) + 1]
    else:
        d = os.environ.get(env, '.')
    d = os.path.abspath(os.path.expanduser(d))
    if not os.path.isdir(d):
        sys.exit(f'{rotulo} directory not found: {d}\n'
                 f'give it with {flag} or in ${env}')
    return d


BASE = _dir('--base', 'UDAEO_BASE', 'work')
PAN = _dir('--pan', 'UDAEO_PAN', 'analysis')

F = {
    'qual180': f'{PAN}/udaeobacter/tabela_qualidade.tsv',
    'qual31': f'{PAN}/faltantes_checkm2/quality_report.tsv',
    'tiers': f'{PAN}/tabela_qualidade_211.tsv',
    'clusters': f'{PAN}/Figuras/clusters_especie.tsv',
    's16': f'{PAN}/16s_vs_da101.tsv',
    'tipos': f'{BASE}/tipos40.tsv',
    'etim': f'{BASE}/etimologias.tsv',
    'vizinhos': f'{BASE}/trabalho/vizinhos.tsv',
    'material': f'{BASE}/material_tipo.tsv',
    'excluidos': f'{BASE}/excluidos.tsv',
    'gtotree': f'{PAN}/filogenia/gtotree/Genomes_summary_info.tsv',
}
SAIDA = f'{BASE}/tabelas'
GENE_16S = 1540.0          # reference length of the 16S rRNA gene, bp

ESCREVER = '--write' in sys.argv or '--escrever' in sys.argv


def le(p, **kw):
    if not os.path.isfile(p):
        print(f'  !! fonte ausente: {p}')
        return []
    with open(p, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t', **kw))


def grava(nome, campos, linhas):
    p = f'{SAIDA}/{nome}'
    if not ESCREVER:
        print(f'  (simulacao) {nome}: {len(linhas)} linhas, {len(campos)} colunas')
        return
    if os.path.isfile(p):
        shutil.copy2(p, p + '.bak')
    os.makedirs(SAIDA, exist_ok=True)
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter='\t',
                           lineterminator='\n', extrasaction='ignore')
        w.writeheader()
        w.writerows(linhas)
    print(f'  escrito {nome}: {len(linhas)} linhas, {len(campos)} colunas')


# ----------------------------------------------------------------- exclusoes
excl = {}
for r in le(F['excluidos']):
    excl[r['cluster'].strip()] = r.get('reason', '').strip()
print(f'exclusoes: {len(excl)}' + (f"  ({', '.join(excl)})" if excl else ''))

# ----------------------------------------------------------------- nomes
etim = {r['cluster']: r for r in le(F['etim'])}
tipos = [r for r in le(F['tipos'])]
tipos_vivos = [r for r in tipos if r['Cluster'] not in excl]
print(f'tipos: {len(tipos)} no arquivo, {len(tipos_vivos)} descritos')


def nome_de(cluster):
    r = etim.get(cluster)
    if not r:
        return ''
    return r.get('full_name') or (f"Udaeobacter {r.get('epithet', '')}".strip())


tipo_de_genoma = {r['Type genome']: r['Cluster'] for r in tipos_vivos}

# ----------------------------------------------------------------- TableS1
clus = {r['genome']: r for r in le(F['clusters'])}
tier = {r['acc']: r for r in le(F['tiers'])}

mapa31 = {
    'Name': 'acc', 'Completeness': 'comp', 'Contamination': 'cont',
}
linhas1, vistos = [], set()
campos180 = None
for r in le(F['qual180']):
    campos180 = campos180 or list(r.keys())
    d = dict(r)
    acc = d['acc']
    vistos.add(acc)
    c = clus.get(acc, {})
    d['Species cluster'] = c.get('cluster', '')
    d['GTDB species'] = c.get('gtdb_species', '')
    d['Quality tier'] = tier.get(acc, {}).get('tier', '')
    d['Type genome of'] = nome_de(tipo_de_genoma.get(acc, ''))
    d['Included in species delimitation'] = 'yes' if acc in clus else 'no'
    d['CheckM2 batch'] = 'initial'
    linhas1.append(d)

for r in le(F['qual31']):
    acc = r.get('Name', '')
    if not acc or acc in vistos:
        continue
    d = {k: '' for k in (campos180 or [])}
    for k, v in r.items():
        alvo = mapa31.get(k, k)
        if alvo in d:
            d[alvo] = v
    d['acc'] = acc
    c = clus.get(acc, {})
    d['Species cluster'] = c.get('cluster', '')
    d['GTDB species'] = c.get('gtdb_species', '')
    d['Quality tier'] = tier.get(acc, {}).get('tier', '')
    d['Type genome of'] = nome_de(tipo_de_genoma.get(acc, ''))
    d['Included in species delimitation'] = 'yes' if acc in clus else 'no'
    d['CheckM2 batch'] = 'supplementary'
    linhas1.append(d)

campos1 = (campos180 or []) + ['Species cluster', 'GTDB species', 'Quality tier',
                               'Type genome of', 'Included in species delimitation',
                               'CheckM2 batch']
campos1 = list(dict.fromkeys(campos1))
grava('TableS1_genomes.tsv', campos1, sorted(linhas1, key=lambda d: d['acc']))

# ----------------------------------------------------------------- TableS2
copias = defaultdict(list)
if os.path.isfile(F['s16']):
    with open(F['s16'], newline='') as fh:
        for campo in csv.reader(fh, delimiter='\t'):
            if len(campo) < 5:
                continue
            qseqid, pident, aln, qlen, bits = campo[:5]
            g = re.sub(r'_\d+$', '', qseqid)
            copias[g].append({
                'pident': float(pident), 'pident_cru': pident.strip(),
                'aln': int(aln), 'qlen': int(qlen), 'bits': float(bits),
            })
else:
    print('  !! sem 16s_vs_da101.tsv; TableS2 nao reconstruida')

linhas2 = []
for g, cs in copias.items():
    melhor = max(cs, key=lambda c: c['qlen'])
    pct = melhor['qlen'] / GENE_16S * 100
    linhas2.append({
        'Genome': g,
        'Type genome of': nome_de(tipo_de_genoma.get(g, '')),
        '16S rRNA copies': len(cs),
        'Longest copy (bp)': melhor['qlen'],
        '% of gene': f"{pct:.1f}",
        'Aligned length (bp)': melhor['aln'],
        'Identity to Y07576 (%)': f"{melhor['pident']:g}",
        'Above 75% of gene': 'yes' if pct >= 75 else 'no',
        'Identity reliable (aligned >=1200 bp)': 'yes' if melhor['aln'] >= 1200 else 'no',
        'Consistent with genus (>=90% to Y07576)': (
            'yes' if melhor['pident'] >= 90 else 'no — likely foreign rRNA in bin'),
    })
campos2 = ['Genome', 'Type genome of', '16S rRNA copies', 'Longest copy (bp)',
           '% of gene', 'Aligned length (bp)', 'Identity to Y07576 (%)',
           'Above 75% of gene', 'Identity reliable (aligned >=1200 bp)',
           'Consistent with genus (>=90% to Y07576)']
if linhas2:
    grava('TableS2_16S_identity.tsv', campos2,
          sorted(linhas2, key=lambda d: d['Genome']))

# ----------------------------------------------------------------- TableS3 e S4
maior_contig = {}
for d in linhas1:
    v = d.get('Max_Contig_Length') or ''
    if str(v).strip():
        try:
            maior_contig[d['acc']] = int(float(v))
        except ValueError:
            pass

gto = {}
for r in le(F['gtotree']):
    chave = r.get('assembly_id') or r.get('accession') or r.get('genome') or ''
    if chave:
        gto[chave.strip()] = r

viz = {r['Cluster']: r for r in le(F['vizinhos'])}
mat = {r['genome']: r for r in le(F['material'])}
s16_por_genoma = {d['Genome']: d for d in linhas2}

linhas3, linhas4 = [], []
for t in tipos_vivos:
    cl, g = t['Cluster'], t['Type genome']
    v, m = viz.get(cl, {}), mat.get(g, {})
    s = s16_por_genoma.get(g, {})
    e = etim.get(cl, {})

    comp = float(t.get('Completeness (%)') or 0)
    cont = float(t.get('Contamination (%)') or 0)
    contigs = int(t.get('Contigs') or 0)
    n50 = int(t.get('Contig N50') or 0)
    maior = maior_contig.get(g, 0)

    rec16 = (s.get('Above 75% of gene') == 'yes')
    recct = contigs < 100
    recn50 = n50 > 25000
    nrec = sum((rec16, recct, recn50))
    recmaior = maior > 100000
    integro = recct and recn50 and recmaior

    linhas3.append({
        'Species': nome_de(cl), 'Clade': t.get('Clade') or e.get('clade', ''),
        'Type genome': g, 'Cluster': cl,
        'Genomes in cluster': t.get('Genomes in cluster', ''),
        'GTDB species': t.get('GTDB species', ''),
        'Genome size (Mb)': t.get('Genome size (Mb)', ''),
        'Contigs': contigs, 'Contig N50 (bp)': n50,
        'GC (mol%)': t.get('GC (mol%)', ''), 'Coverage': t.get('Coverage', ''),
        'Completeness (%)': comp, 'Contamination (%)': cont,
        '16S rRNA (bp)': s.get('Longest copy (bp)', ''),
        '16S % of gene': s.get('% of gene', ''),
        '16S identity to Y07576 (%)': s.get('Identity to Y07576 (%)', ''),
        '16S copies': s.get('16S rRNA copies', 0),
        'Sequencing technology': v.get('Sequencing technology (NCBI)', ''),
        'Assembly method': v.get('Assembly method (NCBI)', ''),
        'Read type': v.get('Read type', ''),
        'Nearest outside ANI (%)': v.get('Nearest outside ANI', ''),
        'Nearest outside genome': v.get('Nearest outside genome', ''),
        'Min intra-cluster ANI (%)': v.get('Min intra-cluster ANI', ''),
        'SeqCode requirements met': 'yes' if (comp > 90 and cont < 5) else 'no',
        'Recommendations met (of 3)': nrec,
        'BioSample': t.get('BioSample', ''), 'BioProject': t.get('BioProject', ''),
        'Country / region': t.get('Country / region', ''),
        'Latitude': t.get('Latitude', ''), 'Longitude': t.get('Longitude', ''),
        'Coordinates': t.get('Lat lon') or (
            f"{t.get('Latitude','')} {t.get('Longitude','')}".strip()),
        'Collection date': t.get('Collection date', ''),
        'Isolation source': t.get('Isolation source', ''),
        'Local environmental context': t.get('Local environmental context', ''),
        'Etymology': e.get('etymology', ''),
    })

    linhas4.append({
        'Cluster': cl, 'Type genome': g, 'Species': nome_de(cl),
        'Clade': t.get('Clade') or e.get('clade', ''),
        'REQ completeness >90%': 'pass' if comp > 90 else 'FAIL',
        'REQ contamination <5%': 'pass' if cont < 5 else 'FAIL',
        'REQ INSDC deposit': 'pass',
        'REC 16S >75% of gene': 'met' if rec16 else (
            'no 16S recovered' if not s else 'not met'),
        'REC contigs <100': 'met' if recct else 'not met',
        'REC N50 >25 kb': 'met' if recn50 else 'not met',
        'Contigs': contigs, 'Contig N50': n50,
        '16S bp': s.get('Longest copy (bp)', ''),
        '16S % of gene': s.get('% of gene', ''),
        '16S identity to Y07576 (%)': s.get('Identity to Y07576 (%)', ''),
        '16S copies': s.get('16S rRNA copies', 0),
        'Recommendations met (of 3)': nrec,
        '5S rRNA': m.get('5S', ''), '16S rRNA': m.get('16S', ''),
        '23S rRNA': m.get('23S', ''), 'tRNA types': m.get('tRNA_aa', ''),
        'MIMAG high quality': 'yes' if (
            m.get('5S') == 'present' and m.get('16S') == 'present'
            and m.get('23S') == 'present' and str(m.get('MIMAG_tRNA_ok', '')).strip().lower() in ('true', 'yes', '1')
            and comp > 90 and cont < 5) else 'no',
        'Read type': v.get('Read type', ''),
        'Largest contig (bp)': maior or '',
        'REC largest contig >100 kb': 'met' if recmaior else 'not met',
        'Integrity (3 parts)': 'met' if integro else 'not met',
        'GToTree SCG hits (of 74)': gto.get(g, {}).get('num_SCG_hits', ''),
        'GToTree SCG completeness (%)': gto.get(g, {}).get('perc_comp', ''),
        'GToTree SCG redundancy (%)': gto.get(g, {}).get('perc_redund', ''),
    })

campos3 = list(linhas3[0].keys()) if linhas3 else []
campos4 = list(linhas4[0].keys()) if linhas4 else []
grava('TableS3_species_details.tsv', campos3,
      sorted(linhas3, key=lambda d: d['Species']))
grava('TableS4_seqcode_compliance.tsv', campos4,
      sorted(linhas4, key=lambda d: d['Cluster']))

# ----------------------------------------------------------------- conferencia
print('--- conferencia contra as tabelas atuais')
for nome, novas, chave in (
        ('TableS1_genomes.tsv', linhas1, 'acc'),
        ('TableS2_16S_identity.tsv', linhas2, 'Genome'),
        ('TableS3_species_details.tsv', linhas3, 'Species'),
        ('TableS4_seqcode_compliance.tsv', linhas4, 'Cluster')):
    p = f'{SAIDA}/{nome}'
    base = p + '.bak' if (ESCREVER and os.path.isfile(p + '.bak')) else p
    antigas = le(base)
    if not antigas:
        continue
    ca = {r.get(chave, r.get('Genome', '')) for r in antigas}
    cn = {str(r.get(chave, '')) for r in novas}
    print(f'  {nome}: antes {len(antigas)}, agora {len(novas)}')
    for rotulo, s in (('so na antiga', ca - cn), ('so na nova', cn - ca)):
        if s:
            amostra = ', '.join(sorted(s)[:6])
            print(f'    {rotulo} ({len(s)}): {amostra}'
                  + (' ...' if len(s) > 6 else ''))

print('--- conferencia de valores na TableS2')
_p2 = f'{SAIDA}/TableS2_16S_identity.tsv'
_base2 = _p2 + '.bak' if (ESCREVER and os.path.isfile(_p2 + '.bak')) else _p2
antigas2 = {r['Genome']: r for r in le(_base2)}
dif = 0
por_col = {}
for d in linhas2:
    a = antigas2.get(d['Genome'])
    if not a:
        continue
    for col in ('Longest copy (bp)', '% of gene', 'Aligned length (bp)',
                'Identity to Y07576 (%)', '16S rRNA copies'):
        va, vn = str(a.get(col, '')).strip(), str(d.get(col, '')).strip()
        if va and va != vn:
            por_col[col] = por_col.get(col, 0) + 1
            if por_col[col] <= 2:
                print(f"    {d['Genome']}  {col}: antes {va!r}, agora {vn!r}")
            dif += 1
print(f'  divergencias de valor: {dif}  por coluna: {por_col or "nenhuma"}')

print('--- contagens da TableS4')
for rotulo, chave, alvo in (('recomendacoes 3 de 3', 'Recommendations met (of 3)', '3'),
                            ('MIMAG alta qualidade', 'MIMAG high quality', 'yes'),
                            ('integridade completa', 'Integrity (3 parts)', 'met')):
    n = sum(1 for d in linhas4 if str(d.get(chave)) == alvo)
    longo = sum(1 for d in linhas4
                if str(d.get(chave)) == alvo and d.get('Read type') == 'long read')
    print(f'  {rotulo}: {n} de {len(linhas4)}  (long read: {longo})')
tipo_leitura = {}
for d in linhas4:
    tipo_leitura[d.get('Read type', '?')] = tipo_leitura.get(d.get('Read type', '?'), 0) + 1
print(f'  por tipo de leitura: {tipo_leitura}')

print()
print('=== TERMINADO ===')
if not ESCREVER:
    print('Nada foi gravado. Run again with --write to apply.')
