#!/usr/bin/env python3
"""18_gunc_five.py - the GUNC screen restricted to the five type genomes with
GToTree single-copy marker redundancy above 10%.

Output: tabelas/gunc_cinco.tsv
"""
import csv, os, pathlib, shutil, subprocess, sys

ALVOS = ['GCA_003219695.1', 'GCA_036488345.1', 'GCA_003218395.1',
         'GCA_057322585.1', 'GCA_963791385.1']
BASE = pathlib.Path(__file__).resolve().parent.parent
WORK = pathlib.Path(os.environ.get('UDAEO_WORK', BASE / 'work'))
TRAB = WORK / 'gunc_cinco'
ENTRADA, SAIDA = TRAB / 'genomas', TRAB / 'saida'
ENTRADA.mkdir(parents=True, exist_ok=True)
SAIDA.mkdir(parents=True, exist_ok=True)

DBDIR = pathlib.Path(os.environ.get('GUNC_DB', WORK / 'gunc_db'))
db = next((p for p in DBDIR.glob('*.dmnd') if p.is_file()), None)
if db is None:
    sys.exit('banco nao encontrado')
print('banco:', db.name, flush=True)

for acc in ALVOS:
    destino = ENTRADA / f'{acc}.fna'
    if destino.exists():
        continue
    origem = None
    for r in (pathlib.Path.home() / 'Pan', BASE, EXT):
        if not r.is_dir():
            continue
        for p in r.rglob(f'*{acc}*.fna'):
            if p.is_file() and p.stat().st_size > 1000:
                origem = p
                break
        if origem:
            break
    if origem:
        shutil.copy(origem, destino)
    else:
        print('   sem .fna:', acc, flush=True)
print(len(list(ENTRADA.glob('*.fna'))), 'genomas prontos', flush=True)

print('rodando GUNC com 2 threads...', flush=True)
r = subprocess.run(['gunc', 'run', '--input_dir', str(ENTRADA),
                    '--db_file', str(db), '--out_dir', str(SAIDA),
                    '--threads', '2', '--file_suffix', '.fna',
                    '--detailed_output'],
                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
print(r.stdout[-1500:], flush=True)
if r.returncode:
    sys.exit('GUNC falhou')

res = next((p for p in SAIDA.rglob('*maxCSS_level.tsv')), None)
if res is None:
    sys.exit('saida nao encontrada')
(BASE / 'tabelas').mkdir(exist_ok=True)
shutil.copy(res, BASE / 'tabelas' / 'gunc_cinco.tsv')
print()
for l in csv.DictReader(res.open(encoding='utf-8'), delimiter='\t'):
    print({k: v for k, v in l.items()
           if k in ('genome', 'taxonomic_level', 'pass.GUNC',
                    'clade_separation_score', 'contamination_portion',
                    'n_effective_surplus_clades')})
print('\ntabela em tabelas/gunc_cinco.tsv')
print('--- concluido ---')
