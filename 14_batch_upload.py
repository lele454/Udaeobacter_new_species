#!/usr/bin/env python3
"""14_batch_upload.py - fill the SeqCode Registry batch-upload template (format 2.0).

Usage:
    python3 scripts/14_batch_upload.py <template.xlsx> [output.xlsx]

Sources: texto/seqcode_registry_completo.md, etimologias.tsv,
tabelas/TableS3_species_details.tsv.
"""
import csv, pathlib, re, shutil, sys
import openpyxl

BASE = pathlib.Path(__file__).resolve().parent.parent
GENERO = 'Udaeobacter'

# --- gênero: do protólogo do manuscrito ---------------------------------
# Se a carga recusar a ordem como parente de um gênero, troque por
# 'incertae sedis (Bacteria)'.
GEN_PARENTE = 'Chthoniobacterales'
GEN_SILABA = "U.dae.o.bac'ter"
GEN_TIPO = 'Udaeobacter salsuginis'
GEN_MORFEMAS = [('Gr.', 'masc. adj.', 'oudaios', 'of the earth'),
                ('N.L.', 'masc. n.', 'bacter', 'a rod')]
GEN_PALAVRA = ('N.L.', 'masc. n.', 'Udaeobacter', 'a rod from the earth')
GEN_DESC = (
    'Predicted free-living aerobic chemoorganotrophs recovered from soils and '
    'other terrestrial substrates worldwide, including grassland, forest, '
    'cropland, paddy, dune, fen and salt-marsh soils, a cave biofilm and a '
    'geothermally heated biological crust. Genomes are streamlined, with '
    '54-58 mol% G+C. The genus is characterized by widespread predicted '
    'auxotrophies for amino acids and vitamins, by the absence of de novo '
    'cobalamin and siderophore biosynthesis with retention of BtuB and of '
    'TonB-dependent receptors, and by an inability to cleave structural '
    'polymers, including cellulose, hemicellulose, pectin, lignin aromatics, '
    'exogenous starch and chitin. Reactive-oxygen defence relies on '
    'peroxiredoxins. No member has been obtained in pure culture. '
    'Circumscription: a genus of the order Chthoniobacterales '
    '(Verrucomicrobiota). Member genomes share at least 72% average '
    'amino-acid identity with one another, whereas the closest relatives '
    'excluded from the genus fall at or below 68%. The 16S rRNA gene is '
    '91.5-97.4% identical to that of clone DA101 (GenBank Y07576). Forty '
    'species are recognized, delimited at 95% average nucleotide identity '
    'and resolving into seven phylogenomic clades; digital DNA-DNA '
    'hybridization between any two type genomes is below 70%.')

LINGUAS = ('N.L.', 'M.L.', 'L.', 'Gr.', 'Lat.')
GENEROS_GRAM = {'masc.', 'fem.', 'neut.'}
NUCLEOS = {'n.', 'adj.'}


def particulas(etim, palavra_final):
    """(silabificacao, morfemas, palavra_cheia, avisos)."""
    etim = (etim or '').strip()
    silaba, resto = '', etim
    m = re.match(r"^([a-z][a-z.'\u2019]*\.)\s+(.*)$", etim, re.I)
    if m and ("'" in m.group(1) or '\u2019' in m.group(1)):
        silaba, resto = m.group(1).rstrip('.'), m.group(2)
    lado = '|'.join(re.escape(x) for x in LINGUAS)
    achados, avisos = [], []
    for seg in [s.strip() for s in resto.split(';') if s.strip()]:
        m = re.match(r'^(' + lado + r')\s+((?:[a-z]+\.\s*)*?)\s*'
                     r'(-?[A-Za-z][A-Za-z \-]*?),\s*(.+)$', seg)
        if not m:
            avisos.append('segmento ignorado: ' + seg)
            continue
        lingua, gram, part, sentido = (g.strip() for g in m.groups())
        toks = gram.split()
        if len(toks) == 2 and toks[0] in NUCLEOS and toks[1] in GENEROS_GRAM:
            gram = f'{toks[1]} {toks[0]}'
            avisos.append(f'ordem corrigida em "{part}": "{" ".join(toks)}" -> "{gram}"')
        achados.append((lingua, gram, part, sentido))
    cheia = next((a for a in achados if a[2] == palavra_final), None)
    if cheia is None:
        avisos.append(f'nenhuma particula igual a "{palavra_final}"')
        cheia = achados[-1] if achados else ('', '', palavra_final, '')
    morfemas = [a for a in achados if a is not cheia]
    if len(morfemas) > 5:
        avisos.append(f'{len(morfemas)} morfemas; a planilha aceita 5')
        morfemas = morfemas[:5]
    return silaba, morfemas, cheia, avisos


def blocos_md(p):
    """{nome: {campo: valor}} a partir do arquivo gerado."""
    texto = p.read_text(encoding='utf-8')
    out = {}
    for m in re.finditer(r'^## (Udaeobacter \S+)\n(.*?)(?=^## |\Z)',
                         texto, re.S | re.M):
        nome, corpo = m.group(1), m.group(2)
        campos = dict(re.findall(r'^\| ([^|]+?) \| ([^|]*?) \|$', corpo, re.M))
        d = re.search(r'\*\*Description\*\*[^\n]*\n\n(.+?)\n\n', corpo, re.S)
        out[nome] = {'campos': {k.strip(): v.strip() for k, v in campos.items()},
                     'descricao': ' '.join(d.group(1).split()) if d else ''}
    return out


tpl = pathlib.Path(sys.argv[1]).expanduser().resolve()
saida = pathlib.Path(sys.argv[2]).expanduser() if len(sys.argv) > 2 else \
    BASE / 'texto' / 'SCR_UploadBatch_Udaeobacter.xlsx'
saida.parent.mkdir(exist_ok=True)
shutil.copy(tpl, saida)

md = blocos_md(BASE / 'texto' / 'seqcode_registry_completo.md')
etims = {l['full_name'] or f"{GENERO} {l['epithet']}": l for l in
         csv.DictReader((BASE / 'etimologias.tsv').open(encoding='utf-8'),
                        delimiter='\t')}
s3 = {l['Species']: l for l in
      csv.DictReader((BASE / 'tabelas' / 'TableS3_species_details.tsv')
                     .open(encoding='utf-8'), delimiter='\t')}

p_cob = BASE / 'cobertura_ncbi.tsv'
cob = {l['assembly']: (l['coverage_ncbi'] or '').strip()
       for l in csv.DictReader(p_cob.open(encoding='utf-8'), delimiter='\t')
       } if p_cob.is_file() else {}

wb = openpyxl.load_workbook(saida)
pn, tg = wb['Proposed Names'], wb['Type Genomes']

# gênero primeiro
linha = [GENERO, 'genus', GEN_DESC, GEN_SILABA, GEN_PARENTE, 'name', GEN_TIPO]
for mo in GEN_MORFEMAS:
    linha += list(mo)
linha += [''] * (4 * (5 - len(GEN_MORFEMAS)))
linha += list(GEN_PALAVRA)
for col, val in enumerate(linha, 1):
    pn.cell(row=4, column=col, value=val)

r_pn, r_tg, avisos, sem_cov = 5, 3, [], []
EXCLUIR = {n.strip() for n in sys.argv[3:]}
if EXCLUIR:
    print('excluidos a pedido:', ', '.join(sorted(EXCLUIR)))

for nome in sorted(md):
    if nome in EXCLUIR:
        continue
    bloco, et = md[nome], etims.get(nome, {})
    epiteto = nome.split()[-1]
    silaba, morf, cheia, avs = particulas(et.get('etymology'), epiteto)
    silaba = silaba or bloco['campos'].get('Syllabification', '').rstrip('.')
    gen = bloco['campos'].get('Nomenclatural type (genome)', '')
    acc = bloco['campos'].get('Source material — Accession', '')
    db_src = bloco['campos'].get('Source material — Database', '').lower()
    if avs:
        avisos.append((nome, avs))

    linha = [nome, 'species', bloco['descricao'], silaba, GENERO, 'assembly', gen]
    for mo in morf:
        linha += list(mo)
    linha += [''] * (4 * (5 - len(morf)))
    linha += list(cheia)
    for col, val in enumerate(linha, 1):
        pn.cell(row=r_pn, column=col, value=val)
    r_pn += 1

    t3 = s3.get(nome, {})
    cov = (t3.get('Coverage') or '').strip() or cob.get(gen, '')
    gc = (t3.get('GC (mol%)') or '').strip()
    if not cov:
        sem_cov.append(nome)
    for col, val in enumerate(
            ['assembly', gen, db_src or 'sra', acc, 'mag',
             float(cov) if cov else None, float(gc) if gc else None], 1):
        tg.cell(row=r_tg, column=col, value=val)
    r_tg += 1

wb.save(saida)
print(f'escrito: {saida}')
print(f'Proposed Names: 1 genero + {r_pn - 5} especies')
print(f'Type Genomes: {r_tg - 3} genomas')
if avisos:
    print('\navisos de etimologia:')
    for nome, avs in avisos:
        for a in avs:
            print(f'  {nome}: {a}')
if sem_cov:
    print(f'\nSEM profundidade de sequenciamento (coluna F, obrigatoria) — '
          f'{len(sem_cov)}:')
    for n in sem_cov:
        print('  ' + n)
print('--- concluido ---')
