#!/usr/bin/env python3
"""16_signal_peptide.py - predict signal peptides (DeepSig, Gram-negative mode) in
the proteins carrying a CAZy hit and cross them with the family, separating
secreted from intracellular enzymes.

Output: tabelas/cazy_secrecao.tsv, and a per-family summary on screen.
"""
import csv, collections, os, pathlib, subprocess, sys

BASE = pathlib.Path(__file__).resolve().parent.parent
WORK = pathlib.Path(os.environ.get('UDAEO_WORK', BASE / 'work'))
TMP = WORK / 'dbcan_db' / 'trabalho'
DS = os.environ.get('DEEPSIG_HOME', str(WORK / 'deepsig'))
JUNTOS = TMP / 'tipos40.faa'

hits = list(csv.DictReader((BASE / 'tabelas' / 'cazy_hits.tsv').open(encoding='utf-8'),
                           delimiter='\t'))
alvo = {f"{h['assembly']}|{h['protein']}" for h in hits}
print(f'{len(hits)} hits em {len(alvo)} proteinas distintas')

sub = TMP / 'cazy_prot.faa'
escrevendo, n = False, 0
with JUNTOS.open(encoding='utf-8') as fin, sub.open('w', encoding='utf-8') as fout:
    for linha in fin:
        if linha.startswith('>'):
            escrevendo = linha[1:].strip().split()[0] in alvo
            n += escrevendo
        if escrevendo:
            fout.write(linha)
print(f'{n} sequencias extraidas para {sub}')

saida = TMP / 'deepsig.gff3'
if not (saida.is_file() and saida.stat().st_size > 0):
    print('rodando DeepSig...', flush=True)
    amb = dict(os.environ, DEEPSIG_ROOT=DS)
    r = subprocess.run(['deepsig', '-f', str(sub), '-o', str(saida),
                        '-k', 'gramn', '-m', 'gff3'],
                       env=amb, stdout=subprocess.DEVNULL,
                       stderr=subprocess.PIPE, text=True)
    if r.returncode:
        sys.exit('DeepSig falhou:\n' + r.stderr[-800:])
    print('DeepSig concluido')
else:
    print(f'reaproveitando {saida}')

com_sinal = set()
for linha in saida.open(encoding='utf-8'):
    if linha.startswith('#') or not linha.strip():
        continue
    c = linha.split('\t')
    if len(c) > 2 and 'signal' in c[2].lower():
        com_sinal.add(c[0])
print(f'{len(com_sinal)} proteinas com peptideo sinal '
      f'({100*len(com_sinal)/max(len(alvo),1):.1f}% das {len(alvo)})')

fam_prot = collections.defaultdict(set)
fam_sec = collections.defaultdict(set)
fam_gen = collections.defaultdict(set)
fam_gen_sec = collections.defaultdict(set)
for h in hits:
    pid = f"{h['assembly']}|{h['protein']}"
    f = h['cazy_family']
    fam_prot[f].add(pid)
    fam_gen[f].add(h['assembly'])
    if pid in com_sinal:
        fam_sec[f].add(pid)
        fam_gen_sec[f].add(h['assembly'])

with (BASE / 'tabelas' / 'cazy_secrecao.tsv').open('w', encoding='utf-8',
                                                   newline='\n') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['cazy_family', 'proteins', 'with_signal_peptide',
                'genomes', 'genomes_with_secreted'])
    for f in sorted(fam_prot):
        w.writerow([f, len(fam_prot[f]), len(fam_sec[f]),
                    len(fam_gen[f]), len(fam_gen_sec[f])])

FOCO = ['GH18', 'GH19', 'GH26', 'GH13', 'GH57', 'GH3', 'GH5', 'GH10', 'GH11',
        'GH28', 'GH23', 'GH2', 'GH94', 'GH130', 'AA1', 'AA3', 'AA4', 'CE1', 'CE4']
print('\nfamilias relevantes ao argumento (prefixo: proteinas / com sinal / genomas com secretada)')
for pref in FOCO:
    ps = {p for f, s in fam_prot.items()
          if f == pref or f.startswith(pref + '_') for p in s}
    se = {p for f, s in fam_sec.items()
          if f == pref or f.startswith(pref + '_') for p in s}
    gs = {g for f, s in fam_gen_sec.items()
          if f == pref or f.startswith(pref + '_') for g in s}
    if ps:
        print(f'   {pref:6s} {len(ps):5d} / {len(se):4d} / {len(gs):2d}/40')
print('\nescrito em tabelas/cazy_secrecao.tsv')
print('--- concluido ---')
