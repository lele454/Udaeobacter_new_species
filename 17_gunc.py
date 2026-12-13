#!/usr/bin/env python3
"""17_gunc.py - screen the 40 type genomes for chimerism with GUNC (proGenomes 2.1).

Output: tabelas/gunc_tipos40.tsv
"""
import csv, os, pathlib, shutil, subprocess, sys

BASE = pathlib.Path(__file__).resolve().parent.parent
WORK = pathlib.Path(os.environ.get('UDAEO_WORK', BASE / 'work'))
DBDIR = pathlib.Path(os.environ.get('GUNC_DB', WORK / 'gunc_db'))
TRAB = WORK / 'gunc_trabalho'
ENTRADA, SAIDA = TRAB / 'genomas', TRAB / 'saida'
CPUS = os.environ.get('UDAEO_CPUS', '2')

db = next((p for p in DBDIR.glob('*.dmnd') if p.is_file()), None)
if db is None:
    sys.exit('nenhum .dmnd em ' + str(DBDIR))
print(f'banco: {db.name} ({db.stat().st_size // 2**30} GB)')

tipos = [l['Type genome'].strip() for l in
         csv.DictReader((BASE / 'tipos40.tsv').open(encoding='utf-8'), delimiter='\t')
         if l.get('Type genome', '').strip()]
ENTRADA.mkdir(parents=True, exist_ok=True)
SAIDA.mkdir(parents=True, exist_ok=True)

raizes = [pathlib.Path.home() / 'Pan', BASE, EXT]
n = 0
for acc in tipos:
    destino = ENTRADA / f'{acc}.fna'
    if destino.exists():
        n += 1
        continue
    origem = None
    for r in raizes:
        if not r.is_dir():
            continue
        for p in r.rglob(f'*{acc}*.fna'):
            if p.is_file() and p.stat().st_size > 0:
                origem = p
                break
        if origem:
            break
    if origem:
        shutil.copy(origem, destino)
        n += 1
    else:
        print('   sem .fna:', acc)
print(f'{n}/{len(tipos)} genomas em {ENTRADA}')

print('rodando GUNC...', flush=True)
r = subprocess.run(['gunc', 'run', '--input_dir', str(ENTRADA),
                    '--db_file', str(db), '--out_dir', str(SAIDA),
                    '--threads', CPUS, '--detailed_output', '--file_suffix', '.fna'],
                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
print(r.stdout[-1200:])
if r.returncode:
    sys.exit('GUNC falhou')

res = next((p for p in SAIDA.rglob('*maxCSS_level.tsv')), None)
if res is None:
    sys.exit('saida do GUNC nao encontrada')
linhas = list(csv.DictReader(res.open(encoding='utf-8'), delimiter='\t'))
(BASE / 'tabelas').mkdir(exist_ok=True)
shutil.copy(res, BASE / 'tabelas' / 'gunc_tipos40.tsv')

col_pass = next((c for c in linhas[0] if 'pass' in c.lower()), None)
reprov = [l for l in linhas
          if str(l.get(col_pass, '')).strip().lower() in ('false', 'no', '0')]
print(f'\n{len(linhas)} genomas avaliados; {len(reprov)} reprovados')
for l in reprov:
    print('  ', {k: v for k, v in l.items()
                 if k in ('genome', 'taxonomic_level', 'contamination_portion',
                          'clade_separation_score', 'n_effective_surplus_clades')})
print('\ntabela em tabelas/gunc_tipos40.tsv')
print('--- concluido ---')
