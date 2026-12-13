#!/usr/bin/env python3
"""13_seqcode_registry.py - collect into a single file every field the SeqCode
Registry requires.

Sources: etimologias.tsv, tabelas/TableS3_species_details.tsv,
tabelas/TableS4_seqcode_compliance.tsv and texto/protologos.md.
Output: texto/seqcode_registry_completo.md
"""
import csv, pathlib, re, sys

BASE = pathlib.Path(__file__).resolve().parent.parent
GENERO = 'Udaeobacter'
LINGUAS_OK = {'L.', 'N.L.'}
GENEROS_GRAM = {'masc.', 'fem.', 'neut.'}


def achar(*rel):
    for r in rel:
        p = BASE / r
        if p.is_file():
            return p
    p = next((q for q in BASE.rglob(pathlib.Path(rel[0]).name)), None)
    if p is None:
        sys.exit('nao encontrado: ' + rel[0])
    return p


def ler_tsv(p):
    with p.open(encoding='utf-8') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def particulas(etim):
    """Separa a etimologia em silabificacao + lista de particulas."""
    etim = (etim or '').strip()
    silaba, resto = '', etim
    m = re.match(r"^([a-z][a-z.'’\u2019]*\.)\s+(.*)$", etim)
    if m and ("'" in m.group(1) or '\u2019' in m.group(1)):
        silaba, resto = m.group(1), m.group(2)
    saida, avisos = [], []
    for seg in [s.strip() for s in resto.split(';') if s.strip()]:
        m = re.match(r'^((?:N\.L\.|M\.L\.|L\.|Gr\.|Lat\.))\s+'
                     r'((?:[a-z]+\.\s*)*?)\s*([A-Za-z-]+),\s*(.+)$', seg)
        if not m:
            avisos.append('segmento sem estrutura reconhecida: ' + seg)
            saida.append({'particula': '', 'lingua': '', 'gramatica': '',
                          'sentido': seg, 'bruto': seg})
            continue
        lingua, gram, part, sentido = (g.strip() for g in m.groups())
        if lingua not in LINGUAS_OK:
            avisos.append(f'lingua "{lingua}" em "{part}" nao e L. nem N.L. (Rule 8)')
        toks = gram.split()
        if len(toks) == 2 and toks[0] == 'n.' and toks[1] in GENEROS_GRAM:
            avisos.append(f'ordem invertida em "{part}": "{gram}" deveria ser '
                          f'"{toks[1]} {toks[0]}"')
        saida.append({'particula': part, 'lingua': lingua, 'gramatica': gram,
                      'sentido': sentido, 'bruto': seg})
    if saida and saida[-1]['lingua'] and saida[-1]['lingua'] not in LINGUAS_OK:
        avisos.append('a particula final precisa ser L. ou N.L.')
    return silaba, saida, avisos


def corpo_protologo(texto, nome):
    """Paragrafo descritivo do protologo, sem a linha de etimologia."""
    alvo = re.escape(nome)
    m = re.search(r'\*\*Description of \*' + alvo + r'\*[^\n]*\*\*\n(.*?)'
                  r'(?=\n\*\*Description of |\Z)', texto, re.S)
    if not m:
        return '', ''
    partes = [b.strip() for b in m.group(1).strip().split('\n\n') if b.strip()]
    clado = next((b for b in partes if b.lower().startswith('clade')), '')
    corpo = [b for b in partes if b is not clado and not b.startswith('*' + GENERO)]
    return clado.rstrip('. '), ' '.join(corpo)


p_etim = achar('etimologias.tsv')
p_s3 = achar('tabelas/TableS3_species_details.tsv', 'TableS3.tsv')
p_s4 = achar('tabelas/TableS4_seqcode_compliance.tsv')
p_prot = achar('texto/protologos.md', 'protologos.md')
print('fontes:')
for p in (p_etim, p_s3, p_s4, p_prot):
    print('  ', p.relative_to(BASE))

etims = ler_tsv(p_etim)
s3 = {l['Species']: l for l in ler_tsv(p_s3)}
s4 = {l['Type genome']: l for l in ler_tsv(p_s4)}
texto_prot = p_prot.read_text(encoding='utf-8')
traços = next((b.strip() for b in texto_prot.split('\n\n')
               if b.strip().startswith('Members of this genus')), '')

p_brutos = BASE / 'dados_brutos_parentais.tsv'
if not p_brutos.is_file():
    p_brutos = BASE / 'dados_brutos.tsv'
brutos = {l['assembly']: l for l in ler_tsv(p_brutos)} if p_brutos.is_file() else {}

linhas, todos_avisos = [], []
linhas.append('# Campos para o SeqCode Registry\n')
linhas.append(f'{len(etims)} especies. Gerado por `scripts/13_seqcode_registry.py`.\n')
linhas.append('Em **Quality assessment** deixe todos os campos em branco: o Registry '
              'calcula a partir do genoma depositado. Os valores do CheckM2 abaixo '
              'servem apenas de conferencia.\n')
linhas.append('---\n')

for l in sorted(etims, key=lambda x: x['epithet']):
    ep, gen = l['epithet'], (l['type_genome'] or '').strip()
    nome = l.get('full_name') or f'{GENERO} {ep}'
    t3, t4 = s3.get(nome, {}), s4.get(gen, {})
    silaba, parts, avisos = particulas(l.get('etymology'))
    clado, corpo = corpo_protologo(texto_prot, nome)
    bioproj = (t3.get('BioProject') or '').strip()
    bs = (t3.get('BioSample') or '').strip()
    if brutos.get(gen) and bioproj and brutos[gen].get('bioproject') not in ('', bioproj):
        avisos.append('BioProject da TableS3 ({}) difere do NCBI ({})'.format(
            bioproj, brutos[gen]['bioproject']))
    if avisos:
        todos_avisos.append((nome, avisos))

    linhas.append(f'## {nome}\n')
    linhas.append('| Campo do formulario | Valor |')
    linhas.append('| --- | --- |')
    linhas.append(f'| Name | {nome} |')
    linhas.append('| Rank | species |')
    linhas.append('| Nomenclatural status | sp. nov. |')
    linhas.append(f'| Syllabification | {silaba or "FALTA"} |')
    linhas.append(f'| Nomenclatural type (genome) | {gen or "FALTA"} |')
    runs = (brutos.get(gen, {}).get('experiments') or '').strip()
    if not runs or runs == 'FALTA':
        runs = (brutos.get(gen, {}).get('runs') or '').strip()
    tem_run = bool(runs) and runs != 'FALTA'
    linhas.append('| Source material — Database | {} |'.format(
        'SRA' if tem_run else 'BioProject'))
    linhas.append('| Source material — Accession | {} |'.format(
        runs if tem_run else (bioproj or 'FALTA')))
    linhas.append('| Publication relation | Proposing the name (effective publication) |')
    linhas.append('')
    linhas.append('**Etymology — particulas**\n')
    linhas.append('| Particle | Language | Grammar | Meaning |')
    linhas.append('| --- | --- | --- | --- |')
    for pa in parts:
        linhas.append('| {} | {} | {} | {} |'.format(
            pa['particula'] or 'REVISAR', pa['lingua'] or 'REVISAR',
            pa['gramatica'] or '', pa['sentido']))
    linhas.append('')
    linhas.append('**Description** (propriedades e circunscricao)\n')
    desc = []
    if traços:
        desc.append(traços)
    if clado:
        desc.append(clado + '.')
    mg = re.search(r'([\d,]+) predicted protein-coding genes', corpo or '')
    props = []
    if (t3.get('Genome size (Mb)') or '').strip():
        props.append(t3['Genome size (Mb)'].strip() + ' Mb genome')
    if (t3.get('GC (mol%)') or '').strip():
        props.append(t3['GC (mol%)'].strip() + ' mol% G+C')
    if mg:
        props.append(mg.group(1) + ' predicted protein-coding genes')
    if props:
        desc.append('; '.join(props) + '.')
    fonte = (t3.get('Isolation source') or '').strip()
    ctx = (t3.get('Local environmental context') or '').strip()
    pais = (t3.get('Country / region') or '').strip()
    limpar = lambda s: re.sub(r'\s{2,}', ' ',
                              re.sub(r'\s*[\[(]ENVO?[:_][^\])]*[\])]', '', s)).strip()
    fonte, ctx = limpar(fonte), limpar(ctx)
    if re.fullmatch(r'ENVO?[:_]?\d+', ctx):
        ctx = ''
    if fonte[:2].istitle():
        fonte = fonte[0].lower() + fonte[1:]
    pais = re.sub(r':(?=\S)', ': ', pais)
    if fonte:
        desc.append('Recovered from {}{}{}.'.format(
            fonte,
            ' (' + ctx + ')' if ctx and ctx.lower() not in fonte.lower() else '',
            ', ' + pais if pais else ''))
    ani = (t3.get('Nearest outside ANI (%)') or '').strip()
    viz = (t3.get('Nearest outside genome') or '').strip()
    if ani and not ani.startswith('no pair'):
        desc.append(f'Delimited at 95% ANI; nearest genome outside the species '
                    f'cluster at {ani}% ANI{" (" + viz + ")" if viz else ""}. '
                    f'dDDH to every other type genome of the genus is below 70%.')
    else:
        desc.append('Delimited at 95% ANI; no genome outside the species cluster '
                    'reaches the 95% threshold. dDDH to every other type genome '
                    'of the genus is below 70%.')
    linhas.append(' '.join(desc) + '\n')
    linhas.append('**Conferencia (nao digitar)**\n')
    for rot, val in (('Completeness (%)', t3.get('Completeness (%)')),
                     ('Contamination (%)', t3.get('Contamination (%)')),
                     ('GC (mol%)', t3.get('GC (mol%)')),
                     ('16S % of gene', t3.get('16S % of gene')),
                     ('16S copies', t3.get('16S copies')),
                     ('23S rRNA', t4.get('23S rRNA')),
                     ('5S rRNA', t4.get('5S rRNA')),
                     ('tRNA types', t4.get('tRNA types')),
                     ('MIMAG high quality', t4.get('MIMAG high quality')),
                     ('BioSample (do MAG)', bs),
                     ('Amostra de origem', brutos.get(gen, {}).get('origem', '')),
                     ('BioProject', bioproj)):
        linhas.append(f'- {rot}: {(val or "").strip() or "—"}')
    linhas.append('')
    if avisos:
        linhas.append('**Avisos**\n')
        for a in avisos:
            linhas.append(f'- {a}')
        linhas.append('')
    linhas.append('---\n')

saida = BASE / 'texto' / 'seqcode_registry_completo.md'
saida.parent.mkdir(exist_ok=True)
saida.write_text('\n'.join(linhas) + '\n', encoding='utf-8')

print(f'\n{len(etims)} especies escritas em {saida}')
if todos_avisos:
    print(f'\n{len(todos_avisos)} especies com avisos:')
    for nome, avs in todos_avisos:
        for a in avs:
            print(f'  {nome}: {a}')
else:
    print('\nnenhum aviso')
print('--- concluido ---')
