#!/usr/bin/env python3
"""15_cazymes.py - annotate CAZymes in the 40 type proteomes with dbCAN (HMMER).

dbCAN cutoffs: e-value < 1e-15 and model coverage > 0.35.
Output: tabelas/cazy_por_genoma.tsv and tabelas/cazy_hits.tsv

Counts in cazy_hits.tsv are domain hits: a protein matching several models of
one family appears once per model.
"""
import csv, os, pathlib, subprocess, sys, collections

BASE = pathlib.Path(__file__).resolve().parent.parent
WORK = pathlib.Path(os.environ.get('UDAEO_WORK', BASE / 'work'))
DB = pathlib.Path(os.environ.get('DBCAN_HMM', WORK / 'dbcan_db' / 'dbCAN.txt'))
TMP = WORK / 'dbcan_db' / 'trabalho'
TMP.mkdir(parents=True, exist_ok=True)
CPUS = os.environ.get('UDAEO_CPUS', '6')
if not DB.is_file():
    sys.exit(f'banco dbCAN nao encontrado em {DB}; aponte DBCAN_HMM')

tipos = [l['Type genome'].strip() for l in
         csv.DictReader((BASE / 'tipos40.tsv').open(encoding='utf-8'), delimiter='\t')
         if l.get('Type genome', '').strip()]
print(f'{len(tipos)} genomas-tipo')

raizes = [pathlib.Path(os.environ['UDAEO_DATA'])] if os.environ.get('UDAEO_DATA') else []
raizes += [BASE, WORK]
mapa = {}
for r in raizes:
    if not r.is_dir():
        continue
    for p in r.rglob('*.faa'):
        if not p.is_file():
            continue
        nome = p.name
        for acc in tipos:
            if acc in nome and acc not in mapa:
                try:
                    with p.open('rb') as fh:
                        if not fh.read(1):
                            continue
                except OSError:
                    continue
                mapa[acc] = p
faltam = [a for a in tipos if a not in mapa]
print(f'{len(mapa)} proteomas localizados; faltam {len(faltam)}')
for a in faltam:
    print('   sem .faa:', a)
if not mapa:
    sys.exit('nenhum proteoma encontrado')

juntos = TMP / 'tipos40.faa'
n_prot = 0
with juntos.open('w', encoding='utf-8') as out:
    for acc, p in sorted(mapa.items()):
        for linha in p.read_text(encoding='utf-8', errors='replace').splitlines():
            if linha.startswith('>'):
                out.write(f'>{acc}|{linha[1:].split()[0]}\n')
                n_prot += 1
            else:
                out.write(linha + '\n')
print(f'{n_prot} proteinas concatenadas em {juntos}')

dom = TMP / 'dbcan.domtblout'
if dom.is_file() and dom.stat().st_size > 0:
    print(f'reaproveitando {dom} ({dom.stat().st_size // 1024} KB)')
    r = None
else:
    print('rodando hmmsearch...', flush=True)
    r = subprocess.run(['hmmsearch', '--domtblout', str(dom), '--cpu', CPUS,
                        '-E', '1e-15', str(DB), str(juntos)],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if r.returncode:
        sys.exit('hmmsearch falhou: ' + r.stderr[-500:])
    print('hmmsearch concluido')

hits = []
for linha in dom.open(encoding='utf-8'):
    if linha.startswith('#'):
        continue
    c = linha.split()
    if len(c) < 23:
        continue
    alvo = c[0]
    familia, hmm_len = c[3], int(c[5])
    ieval = float(c[12])
    hmm_de, hmm_ate = int(c[15]), int(c[16])
    cov = (hmm_ate - hmm_de + 1) / hmm_len
    if ieval < 1e-15 and cov > 0.35:
        acc, prot = alvo.split('|', 1)
        hits.append((acc, prot, familia.replace('.hmm', ''), ieval, round(cov, 3)))

tab = BASE / 'tabelas'
tab.mkdir(exist_ok=True)
with (tab / 'cazy_hits.tsv').open('w', encoding='utf-8', newline='\n') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['assembly', 'protein', 'cazy_family', 'ievalue', 'hmm_coverage'])
    w.writerows(sorted(hits))

CLASSES = ('GH', 'GT', 'PL', 'CE', 'AA', 'CBM')
por_gen = collections.defaultdict(lambda: collections.Counter())
for acc, _, fam, _, _ in hits:
    cl = next((c for c in CLASSES if fam.startswith(c)), 'outro')
    por_gen[acc][cl] += 1
    por_gen[acc]['total'] += 1

with (tab / 'cazy_por_genoma.tsv').open('w', encoding='utf-8', newline='\n') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['assembly'] + list(CLASSES) + ['total'])
    for acc in sorted(mapa):
        c = por_gen.get(acc, collections.Counter())
        w.writerow([acc] + [c.get(k, 0) for k in CLASSES] + [c.get('total', 0)])

print(f'\n{len(hits)} hits acima dos cortes')
tot = collections.Counter()
for acc, _, fam, _, _ in hits:
    tot[next((c for c in CLASSES if fam.startswith(c)), 'outro')] += 1
for cl in CLASSES:
    print(f'   {cl:5s} {tot.get(cl, 0)}')
fam_freq = collections.Counter(f for _, _, f, _, _ in hits)
print('\nfamilias mais frequentes:')
for f, n in fam_freq.most_common(15):
    g = len({a for a, _, ff, _, _ in hits if ff == f})
    print(f'   {f:12s} {n:4d} hits em {g} genomas')
print(f'\nescrito em {tab}/cazy_hits.tsv e cazy_por_genoma.tsv')
print('--- concluido ---')
