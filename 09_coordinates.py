#!/usr/bin/env python3
"""09_coordinates.py - apply coordenadas_manuais.tsv over tipos40.tsv.

ALWAYS run it after 01_type_genomes.py: that script queries NCBI and finds no
coordinates for genomes whose BioSample does not record them but whose source
records do (the physical samples, or the SRA run). Without this step the
coordinates disappear silently on the next run of 01.

Idempotent.
"""
import csv, os, shutil, sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TIPOS = os.path.join(BASE, 'tipos40.tsv')
MAN = os.path.join(BASE, 'coordenadas_manuais.tsv')

if not os.path.isfile(MAN):
    sys.exit(f'sem {MAN}; nada a fazer')

man = {r['genome']: r for r in csv.DictReader(open(MAN, newline=''), delimiter='\t')}
with open(TIPOS, newline='') as fh:
    leitor = csv.DictReader(fh, delimiter='\t')
    campos, linhas = leitor.fieldnames, list(leitor)

n = 0
for d in linhas:
    m = man.get(d.get('Type genome', ''))
    if not m:
        continue
    alterou = False
    if m.get('lat_lon') and not (d.get('Lat lon') or '').strip():
        d['Lat lon'] = m['lat_lon']
        partes = m['lat_lon'].split()
        if len(partes) == 4:
            d['Latitude'] = f'{partes[0]} {partes[1]}'
            d['Longitude'] = f'{partes[2]} {partes[3]}'
        alterou = True
    if m.get('collection_date') and not (d.get('Collection date') or '').strip():
        d['Collection date'] = m['collection_date']
        alterou = True
    if alterou:
        n += 1
        print(f"  {d['Type genome']}: coordenada de {m['source']}")

if n:
    shutil.copy2(TIPOS, TIPOS + '.bak')
    with open(TIPOS, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=campos, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(linhas)
print(f'>> {n} genoma(s) atualizado(s) em tipos40.tsv')
print()
print('=== TERMINADO ===')
