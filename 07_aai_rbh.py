#!/usr/bin/env python3
"""07_aai_rbh.py - average amino acid identity by reciprocal best hits, by the
method described in the manuscript.

Usage:
    python3 07_aai_rbh.py <query_faa_dir> <reference_faa_dir> <reference_list.txt> \
                          <output.tsv> [diamond_binary]

DIAMOND blastp, e-value 1e-5, minimum 30% identity, alignment covering at least
50% of the shorter sequence, and a genome pair reported only with 20 or more
reciprocal best hits - the same criteria the manuscript describes.

It runs DIAMOND twice rather than 2xN times: the proteomes are concatenated with
the assembly accession in each identifier and the two sets compared in one pass,
from which every pair follows.

Prints a completion notice.
Output in English.
"""
import csv
import os
import shutil
import subprocess
import sys
from collections import defaultdict


def concatena(faa_dir, accs, destino):
    n = 0
    with open(destino, 'w') as out:
        for a in accs:
            p = None
            for nome in (f'{a}.faa', f'{a}.fna.faa', f'{a}.protein.faa'):
                q = os.path.join(faa_dir, nome)
                if os.path.isfile(q):
                    p = q
                    break
            if not p:
                print(f'   !! sem proteoma para {a}')
                continue
            n += 1
            i = 0
            ultimo = '\n'
            for linha in open(p, errors='replace'):
                if linha.startswith('>'):
                    i += 1
                    if ultimo != '\n':
                        out.write('\n')   # arquivo sem quebra final gruda o cabecalho
                    out.write(f'>{a}@{i}\n')
                    ultimo = '\n'
                else:
                    out.write(linha)
                    ultimo = linha[-1:] or '\n'
            if ultimo != '\n':
                out.write('\n')
    return n


def roda(dmnd, q, db, saida, threads=4):
    subprocess.run([dmnd, 'makedb', '--in', db, '-d', db + '.dmnd',
                    '--quiet'], check=True)
    subprocess.run([dmnd, 'blastp', '-q', q, '-d', db + '.dmnd', '-o', saida,
                    '--evalue', '1e-5', '--id', '30', '--query-cover', '0',
                    '--max-target-seqs', '1', '--threads', str(threads),
                    '--outfmt', '6', 'qseqid', 'sseqid', 'pident', 'length',
                    'qlen', 'slen', '--quiet'], check=True)


def melhores(p):
    """{query: (subject, pident)} com o filtro de cobertura de 50% do menor."""
    out = {}
    for linha in open(p):
        c = linha.rstrip('\n').split('\t')
        if len(c) < 6:
            continue
        q, s, pid, aln, ql, sl = c[0], c[1], float(c[2]), int(c[3]), int(c[4]), int(c[5])
        if aln < 0.5 * min(ql, sl):
            continue
        if q not in out or pid > out[q][1]:
            out[q] = (s, pid)
    return out


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    qdir, rdir, lista_ref, saida = sys.argv[1:5]
    dmnd = sys.argv[5] if len(sys.argv) > 5 else (shutil.which('diamond') or 'diamond')

    qaccs = sorted({os.path.basename(f).split('.faa')[0]
                    for f in os.listdir(qdir) if f.endswith('.faa')})
    raccs = [l.strip() for l in open(lista_ref) if l.strip()]
    print(f'>> consulta: {len(qaccs)} genomas | referencia: {len(raccs)} genomas')

    tmp = os.path.join(os.path.dirname(saida) or '.', 'tmp_aai')
    os.makedirs(tmp, exist_ok=True)
    fq, fr = os.path.join(tmp, 'q.faa'), os.path.join(tmp, 'r.faa')
    nq = concatena(qdir, qaccs, fq)
    nr = concatena(rdir, raccs, fr)
    print(f'>> proteomas concatenados: {nq} consulta, {nr} referencia')

    print('>> DIAMOND, ida')
    roda(dmnd, fq, fr, os.path.join(tmp, 'qr.tsv'))
    print('>> DIAMOND, volta')
    roda(dmnd, fr, fq, os.path.join(tmp, 'rq.tsv'))

    qr, rq = melhores(os.path.join(tmp, 'qr.tsv')), melhores(os.path.join(tmp, 'rq.tsv'))
    pares = defaultdict(list)
    for q, (s, pid) in qr.items():
        if rq.get(s, (None,))[0] == q:
            pares[(q.split('@')[0], s.split('@')[0])].append(pid)

    linhas = []
    for (a, b), pids in sorted(pares.items()):
        if len(pids) < 20:
            continue
        linhas.append({'Query genome': a, 'Reference genome': b,
                       'Reciprocal best hits': len(pids),
                       'AAI (%)': round(sum(pids) / len(pids), 2)})
    with open(saida, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['Query genome', 'Reference genome',
                                           'Reciprocal best hits', 'AAI (%)'],
                           delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(sorted(linhas, key=lambda d: (d['Query genome'], -d['AAI (%)'])))
    print(f'>> escrito {saida}: {len(linhas)} pares com 20 ou mais RBH')

    print(f'\n{"genoma":22s} {"melhor AAI":>11s} {"contra":22s} {"RBH":>5s}')
    for a in qaccs:
        meus = [d for d in linhas if d['Query genome'] == a]
        if not meus:
            print(f'{a:22s} {"nenhum par":>11s} {"-":22s} {"-":>5s}')
        else:
            m = max(meus, key=lambda d: d['AAI (%)'])
            print(f'{a:22s} {m["AAI (%)"]:11.2f} {m["Reference genome"]:22s} '
                  f'{m["Reciprocal best hits"]:5d}')
    print('\n>> a faixa intragenerica do manuscrito: AAI de 72,2 a 99,8%, e o')
    print('   parente mais proximo nunca abaixo de 80,4%. Valor abaixo de 72%')
    print('   contra todos, ou ausencia de par com 20 RBH, coloca o genoma fora')
    print('   do genero com numero, e nao por ausencia de sinal de ANI.')
    sys.stderr.write('\a')
    print(f'\n=== TERMINADO ===')


if __name__ == '__main__':
    main()
