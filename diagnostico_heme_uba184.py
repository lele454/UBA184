#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
diagnostico_heme_uba184.py  -  conserta dois erros do teste anterior

NAO recalcula nada: le as arvores e os blastp que genes_heme_uba184.py ja
deixou em 27_genes_heme.

ERRO 1  monofilia em arvore nao enraizada
  Arvore de gene do IQ-TREE nao tem raiz; a que esta escrita no arquivo e
  arbitraria. Testar "este genero e um clado" nessa raiz e errado: o teste
  certo e CLA, isto e, o grupo ou o seu complemento aparece como clado. Um
  genero perfeitamente coeso sai parafiletico se a raiz arbitraria cair
  dentro dele, e isso atinge mais o maior genero, que e Lutacidiplasma.

ERRO 2  mediana cega a bimodalidade
  Se metade das copias de um gene fosse ortologa a 60% e a outra metade
  paraloga a 35%, a mediana daria uns 54% e eu leria como "sem parologia".
  54% e o valor que Gimliplasma deu em hemB. Entao aqui saem os quartis e o
  maior salto na distribuicao ordenada, que e o que denuncia duas nuvens.

E O QUE FALTAVA
  Quando um genero nao e cla, quantas pecas ele forma e de que tamanho. Uma
  ponta solta entre 40 nao e parologia, e ruido. Vinte contra vinte e.

SAIDAS
    27_genes_heme/diagnostico_*.tsv

COMO RODAR
    python3 diagnostico_heme_uba184.py
"""

import os, sys, csv, glob
from collections import defaultdict, Counter

try:
    import numpy as np
except ImportError:
    sys.exit("Falta numpy.  pip install numpy")

GENES = ["hemA", "hemB", "hemC", "hemD", "hemE", "hemH"]
REF = "Lutacidiplasma"

def achar():
    for d in (os.getcwd(), os.path.expanduser("~/Downloads")):
        for p in glob.glob(os.path.join(d, "**", "27_genes_heme"), recursive=True):
            return p
    casa = os.path.expanduser("~")
    for base in ("/media", "/mnt", "/run/media", casa):
        for p in glob.glob(os.path.join(base, "*", "*", "UBA184", "27_genes_heme")):
            return p
        for p in glob.glob(os.path.join(base, "*", "UBA184", "27_genes_heme")):
            return p
        for p in glob.glob(os.path.join(base, "UBA184", "27_genes_heme")):
            return p
    sys.exit("Nao achei a pasta 27_genes_heme.  Rode genes_heme_uba184.py antes.")

D = achar()
print("pasta:", D)

def le_newick(txt):
    txt = txt.strip().rstrip(";")
    pos = [0]
    def no():
        kids = []
        if txt[pos[0]] == "(":
            pos[0] += 1
            while True:
                kids.append(no())
                if txt[pos[0]] == ",":
                    pos[0] += 1
                else:
                    break
            pos[0] += 1
        i = pos[0]
        while pos[0] < len(txt) and txt[pos[0]] not in ",():":
            pos[0] += 1
        rot = txt[i:pos[0]].strip().strip("'\"")
        if pos[0] < len(txt) and txt[pos[0]] == ":":
            pos[0] += 1
            while pos[0] < len(txt) and (txt[pos[0]].isdigit() or txt[pos[0]] in ".eE-+"):
                pos[0] += 1
        return {"kids": kids, "nome": rot}
    return no()

def pontas(n):
    if not n["kids"]:
        return [n["nome"]]
    o = []
    for k in n["kids"]:
        o += pontas(k)
    return o

# ====================================================== 1. cla
print("\n" + "=" * 72)
print("1. CADA GENERO E UM CLA?  (teste certo para arvore sem raiz)")
print("=" * 72)
print("   cla = o grupo OU o seu complemento aparece como clado\n")
print("   %-16s %s" % ("genero", "  ".join("%-9s" % g for g in GENES)))
res, pecas_tab = {}, {}
for gene in GENES:
    tre = os.path.join(D, "%s.aln.treefile" % gene)
    if not os.path.exists(tre):
        print("   (sem arvore para %s)" % gene); continue
    T = le_newick(open(tre).read())
    nos = []
    def junta(n):
        for k in n["kids"]:
            junta(k)
        nos.append(n)
    junta(T)
    conj = {id(n): frozenset(pontas(n)) for n in nos}
    todos = conj[id(T)]
    porgen = defaultdict(set)
    for p in todos:
        porgen[p.split("__")[0]].add(p)
    for ge, alvo in porgen.items():
        alvo = frozenset(alvo)
        comp = todos - alvo
        cla = (len(alvo) == 1 or len(comp) == 0
               or any(conj[id(n)] == alvo or conj[id(n)] == comp for n in nos))
        # pecas: maiores grupos puros do genero na arvore como escrita
        puros, cobertos = [], set()
        for n in sorted(nos, key=lambda x: -len(conj[id(x)])):
            s = conj[id(n)]
            if s <= alvo and not (s & cobertos):
                puros.append(len(s)); cobertos |= s
        res[(ge, gene)] = cla
        pecas_tab[(ge, gene)] = (len(alvo), sorted(puros, reverse=True))
linhas = []
for ge in sorted(set(g for g, _ in res)):
    cel = []
    for gene in GENES:
        c = res.get((ge, gene))
        if c is None:
            cel.append("-        "); continue
        n, pz = pecas_tab[(ge, gene)]
        cel.append("%-9s" % ("cla" if c else "%d/%d" % (pz[0] if pz else 0, n)))
    print("   %-16s %s" % (ge[:16], " ".join(cel)))
    linhas.append([ge] + ["cla" if res.get((ge, g)) else
                          ("%d/%d" % (pecas_tab[(ge, g)][1][0],
                                      pecas_tab[(ge, g)][0])
                           if (ge, g) in pecas_tab else "") for g in GENES])
with open(os.path.join(D, "diagnostico_cla.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genero"] + GENES)
    for l in linhas:
        w.writerow(l)
print("\n   onde nao e cla, mostro maior_peca/total do genero.")
print("   39/40 e uma ponta solta, ruido.  20/40 seria parologia de verdade.")

# ====================================================== 2. pecas
print("\n" + "=" * 72)
print("2. OS QUE NAO SAO CLA, EM DETALHE")
print("=" * 72)
algum = False
for (ge, gene), cla in sorted(res.items()):
    if cla:
        continue
    n, pz = pecas_tab[(ge, gene)]
    if len(pz) > 1 and pz[1] >= 3 and pz[0] < 0.9 * n:
        marca = "  <- duas nuvens de verdade"
    elif pz and pz[0] >= n - 2:
        marca = "  (so %d ponta(s) solta(s): ruido)" % (n - pz[0])
    else:
        marca = ""
    print("   %-16s %-5s  %2d pontas em %d pecas: %s%s"
          % (ge[:16], gene, n, len(pz), " ".join(str(x) for x in pz[:8]), marca))
    algum = True
if not algum:
    print("   todos os generos sao cla em todas as arvores.")

# ====================================================== 3. distribuicao
print("\n" + "=" * 72)
print("3. A IDENTIDADE E UMA NUVEM SO, OU DUAS?")
print("=" * 72)
print("   quartis contra %s e o maior salto na distribuicao ordenada\n" % REF)
print("   %-16s %-5s %6s %6s %6s %6s %6s %7s"
      % ("genero", "gene", "n", "min", "q1", "mediana", "q3", "salto"))
linhas = []
for gene in GENES:
    pid = os.path.join(D, "%s.pid.tsv" % gene)
    if not os.path.exists(pid):
        continue
    vals = defaultdict(list)
    with open(pid) as fh:
        for linha in fh:
            c = linha.rstrip("\n").split("\t")
            if len(c) < 4 or c[0] == c[1]:
                continue
            try:
                p, cov = float(c[2]), float(c[3])
            except ValueError:
                continue
            if cov < 50:
                continue
            ga, gb = c[0].split("__")[0], c[1].split("__")[0]
            if gb == REF and ga != REF:
                vals[ga].append(p)
    for ge in sorted(vals):
        v = np.sort(np.array(vals[ge]))
        if len(v) < 8:
            continue
        q1, md, q3 = np.percentile(v, [25, 50, 75])
        d = np.diff(v)
        isalto = int(np.argmax(d)) if len(d) else 0
        salto = float(d[isalto]) if len(d) else 0.0
        # um salto grande no meio da distribuicao separa duas nuvens
        meio = 0.15 * len(v) < isalto < 0.85 * len(v)
        marca = "  <- duas nuvens" if (salto > 8 and meio) else ""
        print("   %-16s %-5s %6d %6.1f %6.1f %6.1f %6.1f %7.1f%s"
              % (ge[:16], gene, len(v), v[0], q1, md, q3, salto, marca))
        linhas.append([ge, gene, len(v), "%.1f" % v[0], "%.1f" % q1,
                       "%.1f" % md, "%.1f" % q3, "%.1f" % salto,
                       "sim" if (salto > 8 and meio) else "nao"])
with open(os.path.join(D, "diagnostico_identidade.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genero", "gene", "n", "min", "q1", "mediana", "q3",
                "maior_salto", "duas_nuvens"])
    for l in linhas:
        w.writerow(l)
print("\n   escrito: diagnostico_cla.tsv, diagnostico_identidade.tsv")
print("\n   o que procurar: Gimliplasma em hemB com duas nuvens, e nao-cla em")
print("   duas pecas grandes.  As duas coisas juntas seriam parologia; so uma")
print("   delas, nao.  Nenhuma, e o rearranjo fica de pe como esta escrito.")
print("\nTERMINOU")
