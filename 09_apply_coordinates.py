#!/usr/bin/env python3
"""09_apply_coordinates.py - apply manual_coordinates.tsv to the type table.

Run this AFTER 01_designate_types.py. That script queries NCBI and finds no
coordinates for a genome whose own BioSample records none, even where the
records it derives from - the physical biosamples co-assembled into the MAG, or
the sequencing run named in its derived_from field - do record them. Without this
step those coordinates vanish silently at the next run of 01.

manual_coordinates.tsv carries, for each genome, the coordinate, the collection
date where it is likewise recovered from a parent record, and the source of
each, so that the provenance can be stated in the supplementary table.

Idempotent: a field already filled is never overwritten.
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
