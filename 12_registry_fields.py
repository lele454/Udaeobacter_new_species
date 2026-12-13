#!/usr/bin/env python3
"""12_registry_fields.py - write, for each species, the fields the SeqCode
Registry's guided registration asks for, in the order it asks for them.

Usage:
    python3 12_registry_fields.py <protologues.md> <etymologies.tsv> <output.md>
                                  [--details TableS3.tsv] [--dddh TableS5.tsv]
                                  [--genus Udaeobacter] [--type-species salsuginis]

etymologies.tsv pairs each epithet with its type genome; it holds every name,
where the type table carries an epithet only for names that existed before this
work.

The Registry has no bulk upload: each name goes through a guided form. This
script registers nothing. It writes one block per species holding exactly what
the form wants, so that each field is one copy-paste.

The description and the etymology are kept apart because the Registry keeps them
apart. Two kinds of description can be written:

  without --details   the protologue text with the etymology removed
  with --details      a description built for the form's own prompt, "indicate
                      the properties of the taxon and the circumscription": what
                      the organism is predicted to be and do, and what delimits
                      it from its relatives. Assembly statistics and BioSample
                      provenance are left out, since those belong to the
                      type-material record and to the paper.

Nothing is asserted that the tables do not carry. Biotin auxotrophy is reported
only where the protologue states it, which is clades C1 and C2; it was not
characterised elsewhere.

Reference strain is left empty on purpose: it is filled only where the genome
comes from a culture, and these are metagenome-assembled genomes.
"""
import csv
import re
import sys

TRACOS_GENERO = (
    "As in every member of the genus characterised to date, it lacks de novo "
    "cobalamin biosynthesis while retaining BtuB and an adenosyltransferase, "
    "lacks siderophore biosynthesis while retaining TonB-dependent receptors, "
    "encodes no capacity to cleave cellulose, hemicellulose, pectin, lignin "
    "aromatics, exogenous starch or chitin, and relies on peroxiredoxins for "
    "reactive-oxygen defence."
)


def argumento(flag, padrao=None):
    return sys.argv[sys.argv.index(flag) + 1] if flag in sys.argv else padrao


def protologos(caminho):
    """Yield (species, etymology, body, genes, biotin) per protologue block."""
    texto = open(caminho, encoding="utf-8").read()
    for b in re.split(r"^\*\*Description of ", texto, flags=re.M)[1:]:
        cabecalho, _, resto = b.partition("\n")
        especie = re.sub(r"\*|sp\. nov\.|\*\*", "", cabecalho).strip().rstrip(".")
        m = re.search(r"^\s*\*?" + re.escape(especie.split()[-1]) +
                      r"\*?\s*\((.+?)\)\.\s*", resto, flags=re.S | re.M)
        if not m:
            m = re.search(r"\((([a-z]\w*\.|\s).+?)\)\.\s*", resto, flags=re.S)
        etimologia = m.group(1).strip() if m else ""
        corpo = (resto[m.end():] if m else resto).strip()
        corpo = re.sub(r"\s+", " ", corpo).strip()

        g = re.search(r"([\d,]+)\s+(?:predicted\s+)?protein-coding genes", corpo)
        genes = g.group(1) if g else ""
        if "not predicted to be a biotin auxotroph" in corpo:
            biotina = "no"
        elif "predicted to be a biotin auxotroph" in corpo:
            biotina = "yes"
        else:
            biotina = ""
        yield especie, etimologia, corpo, genes, biotina


def descricao_registro(r, genes, biotina, dddh):
    """Properties and circumscription, in the form's own terms."""
    p = []
    fonte = (r.get("Isolation source") or "").strip().rstrip(".")
    pais = (r.get("Country / region") or "").split(":")[0].strip()
    onde = f" recovered from {fonte[0].lower() + fonte[1:]}" if fonte else ""
    onde += f" in {pais}" if pais else ""
    p.append(f"Predicted free-living aerobic chemoorganotroph{onde}.")

    tam, gc = (r.get("Genome size (Mb)") or "").strip(), (r.get("GC (mol%)") or "").strip()
    bits = []
    if tam:
        bits.append(f"{tam} Mb")
    if gc:
        bits.append(f"{gc} mol% G+C")
    if genes:
        bits.append(f"{genes} predicted protein-coding genes")
    if bits:
        p.append("The type genome is " + ", ".join(bits) + ".")

    if biotina == "yes":
        p.append("Predicted to be a biotin auxotroph.")
    elif biotina == "no":
        p.append("Not predicted to be a biotin auxotroph.")

    p.append(TRACOS_GENERO)

    clado = (r.get("Clade") or "").strip()
    circ = ["Circumscribed as a species-level cluster at 95% or more average "
            "nucleotide identity over at least 50% bidirectional aligned fraction"]
    if clado:
        circ.append(f", within clade {clado} of the genus")
    circ.append(".")
    p.append("".join(circ))

    ani = (r.get("Nearest outside ANI (%)") or "").strip()
    viz = (r.get("Nearest outside genome") or "").strip()
    if ani and viz:
        frase = (f"The nearest genome outside the species, {viz}, shares "
                 f"{ani}% average nucleotide identity")
        if dddh:
            frase += f" and {dddh}% digital DNA-DNA hybridization"
        p.append(frase + ".")

    n = (r.get("Genomes in cluster") or "").strip()
    if n == "1":
        p.append("The species is represented by a single genome.")
    elif n:
        p.append(f"The species comprises {n} genomes.")
    return " ".join(p)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    prot_md, etim_tsv, saida = sys.argv[1], sys.argv[2], sys.argv[3]
    genero = argumento("--genus", "Udaeobacter")
    especie_tipo = argumento("--type-species")
    det_tsv, dddh_tsv = argumento("--details"), argumento("--dddh")

    with open(etim_tsv, newline="", encoding="utf-8") as fh:
        etim = list(csv.DictReader(fh, delimiter="\t"))
    por_nome = {}
    for r in etim:
        ep, gen = (r.get("epithet") or "").strip(), (r.get("type_genome") or "").strip()
        if ep:
            por_nome[ep] = gen
        nome = (r.get("full_name") or "").strip()
        if nome:
            por_nome.setdefault(nome.split()[-1], gen)

    detalhes = {}
    if det_tsv:
        with open(det_tsv, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                detalhes[(r.get("Species") or "").strip().split()[-1]] = r

    # dDDH of each type against its nearest genome outside the species
    dddh = {}
    if dddh_tsv:
        limpa = lambda s: s.replace("Udaeobacter_", "").strip()
        with open(dddh_tsv, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                q, s = limpa(r.get("query", "")), limpa(r.get("subject", ""))
                for a, b in ((q, s), (s, q)):
                    if a in detalhes:
                        alvo = (detalhes[a].get("Nearest outside genome") or "").strip()
                        if alvo and b == limpa(alvo):
                            dddh[a] = r.get("d4", "")

    linhas, n, faltam = [], 0, []
    for especie, etimologia, corpo, genes, biotina in protologos(prot_md):
        n += 1
        ep = especie.split()[-1]
        genoma = por_nome.get(ep, "")
        if not genoma:
            faltam.append(especie)
        r = detalhes.get(ep)
        desc = descricao_registro(r, genes, biotina, dddh.get(ep)) if r else corpo

        linhas += [
            f"## {n}. {especie}\n",
            f"**Name** (specific epithet)\n\n`{ep}`\n",
            f"**Classification**\n\n`{genero}`\n",
            f"**Type material** (INSDC assembly accession)\n\n`{genoma or 'FALTA'}`\n",
            "**Reference strain**\n\n_leave empty: metagenome-assembled genome_\n",
            "**Description** (properties of the taxon and circumscription, "
            "not the etymology)\n\n" + desc + "\n",
            f"**Etymology**\n\n{etimologia}\n",
            "---\n",
        ]

    cabeca = [f"# SeqCode Registry — fields for {n} species of *{genero}*\n",
              "One block per name, in the order the guided registration asks for",
              "them. Every name goes into a single Register List; for a manuscript",
              "under review, submit it with \"Submit register list for evaluation\".\n"]
    if especie_tipo:
        cabeca.append(f"The genus entry takes its own description and etymology, and "
                      f"its nomenclatural type is *{genero} {especie_tipo}*. Register "
                      f"that species first, so the genus can point at it.\n")
    if not det_tsv:
        cabeca.append("_Descriptions are the protologue text. Pass --details "
                      "TableS3.tsv for descriptions written to the form's own "
                      "prompt._\n")

    with open(saida, "w", encoding="utf-8") as fh:
        fh.write("\n".join(cabeca) + "\n\n" + "\n".join(linhas))

    print(f">> {n} species written to {saida}")
    print(f">> descriptions: {'form-style (--details)' if det_tsv else 'protologue text'}"
          + (f", dDDH added for {len(dddh)}" if dddh else ""))
    if faltam:
        print(f">> !! no type genome matched for {len(faltam)}: {', '.join(faltam[:5])}")
    print()
    print("=== TERMINADO ===")


if __name__ == "__main__":
    main()
