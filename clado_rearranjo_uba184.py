#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
clado_rearranjo_uba184.py  -  o rearranjo do heme e um evento so?

Tres generos tem hemA ao lado de hemB, adjacencia que nao existe em nenhum
dos 97 genomas de Lutacidiplasma: JAJYEA01, JAJZYH01 e JAKATE01. Se os tres
forem um clado, o rearranjo e UM evento herdado. Se estiverem espalhados pela
arvore, sao varios eventos independentes, ou um evento seguido de reversoes.
Sao frases diferentes na Discussao.

O QUE DECIDE
  Nao basta que os tres apareçam juntos: o clado minimo que os contem nao
  pode trazer de brinde generos que mantem o arranjo ancestral. Se trouxer, o
  rearranjo nao e sinapomorfia limpa, e o script diz isso em vez de arredondar
  a favor.

O QUE SAI
  o clado minimo que contem os tres, seu suporte, quem mais esta dentro, a
  monofilia de cada genero, e o grupo irmao.

ENTRADAS
    10_arvore_final/ a arvore e final_tips.tsv

SAIDAS
    26_clado/

COMO RODAR
    python3 clado_rearranjo_uba184.py
"""

import os, sys, csv, glob
from collections import defaultdict, Counter

ALVOS = ["JAJYEA01", "JAJZYH01", "JAKATE01"]
JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")

def achar_raiz():
    cands, d = [], os.path.abspath(os.getcwd())
    while True:
        cands += [d, os.path.join(d, "UBA184")]
        p = os.path.dirname(d)
        if p == d:
            break
        d = p
    casa = os.path.expanduser("~")
    for base in (os.path.join(casa, "Downloads"), casa, "/media", "/mnt", "/run/media"):
        if not os.path.isdir(base):
            continue
        cands.append(os.path.join(base, "UBA184"))
        try:
            for n1 in sorted(os.listdir(base))[:40]:
                p1 = os.path.join(base, n1)
                if os.path.isdir(p1):
                    cands.append(os.path.join(p1, "UBA184"))
                    try:
                        for n2 in sorted(os.listdir(p1))[:40]:
                            cands.append(os.path.join(p1, n2, "UBA184"))
                    except OSError:
                        pass
        except OSError:
            pass
    seen = set()
    for c in cands:
        c = os.path.abspath(c)
        if c in seen:
            continue
        seen.add(c)
        if os.path.isdir(os.path.join(c, "10_arvore_final")):
            return c
    sys.exit("Nao achei a pasta UBA184 com 10_arvore_final dentro.")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)
SAIDA = os.path.join(RAIZ, "26_clado")
try:
    os.makedirs(SAIDA, exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "26_clado")
    os.makedirs(SAIDA, exist_ok=True)
    print("   aviso: gravando fora do projeto")
print("saida:", SAIDA)

# --------------------------------------------------------------- entradas
tp = os.path.join(RAIZ, "10_arvore_final", "final_tips.tsv")
if not os.path.exists(tp):
    sys.exit("Falta 10_arvore_final/final_tips.tsv")
with open(tp) as fh:
    todas = list(csv.DictReader(fh, delimiter="\t"))
col_tip = next((c for c in ("tip", "tip_label", "label", "genome")
                if c in todas[0]), None)
if not col_tip:
    sys.exit("Nao achei a coluna da ponta em final_tips.tsv.  Colunas: %s"
             % ", ".join(todas[0]))
print("   coluna da ponta: %s" % col_tip)
SP_DE_PONTA, FORA = {}, set()
for r in todas:
    sp = r["gtdb_species"]
    if sp == "outgroup":
        FORA.add(r[col_tip]); continue
    SP_DE_PONTA[r[col_tip]] = sp
a, b = JUNTAR
SP_DE_PONTA = {k: (a if v == b else v) for k, v in SP_DE_PONTA.items()}
def genero(sp):
    t = sp.replace("s__", "").split()
    return t[0] if t else sp
print("   pontas do grupo interno: %d   externo: %d" % (len(SP_DE_PONTA), len(FORA)))

cand = []
for pad in ("*.treefile", "*.contree", "*.nwk", "*.tree", "*.newick"):
    cand += glob.glob(os.path.join(RAIZ, "10_arvore_final", pad))
if not cand:
    sys.exit("Nao achei a arvore em 10_arvore_final.")
ARV = sorted(cand, key=os.path.getsize)[-1]
print("   arvore: %s" % os.path.basename(ARV))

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
        bl = 0.0
        if pos[0] < len(txt) and txt[pos[0]] == ":":
            pos[0] += 1; j = pos[0]
            while pos[0] < len(txt) and (txt[pos[0]].isdigit() or txt[pos[0]] in ".eE-+"):
                pos[0] += 1
            try:
                bl = float(txt[j:pos[0]])
            except ValueError:
                bl = 0.0
        return {"kids": kids, "nome": rot, "bl": bl}
    return no()

T = le_newick(open(ARV).read())

def pontas(n):
    if not n["kids"]:
        return [n["nome"]]
    out = []
    for k in n["kids"]:
        out += pontas(k)
    return out

todas_pontas = pontas(T)
casadas = [p for p in todas_pontas if p in SP_DE_PONTA]
print("   pontas na arvore: %d   casadas com especies: %d"
      % (len(todas_pontas), len(casadas)))
if len(casadas) < 0.9 * len(SP_DE_PONTA):
    sys.exit("Nao consegui casar as pontas; pare aqui e confira final_tips.tsv.")

# reenraiza no grupo externo, se ele estiver na arvore
def poda(n, manter):
    if not n["kids"]:
        return dict(n) if n["nome"] in manter else None
    fs = [poda(k, manter) for k in n["kids"]]
    fs = [f for f in fs if f]
    if not fs:
        return None
    if len(fs) == 1:
        f = fs[0]; f["bl"] += n["bl"]; return f
    return {"kids": fs, "nome": n["nome"], "bl": n["bl"]}

dentro = set(SP_DE_PONTA)
TI = poda(T, dentro)
if TI is None:
    sys.exit("A poda ao grupo interno nao deixou nada.")
print("   apos podar o grupo externo: %d pontas" % len(pontas(TI)))

# --------------------------------------------------------------- analise
GEN_DE_PONTA = {p: genero(SP_DE_PONTA[p]) for p in SP_DE_PONTA}
por_genero = defaultdict(set)
for p, ge in GEN_DE_PONTA.items():
    por_genero[ge].add(p)

print("\n" + "=" * 68)
print("CADA GENERO E MONOFILETICO?")
print("=" * 68)
nos = []
def junta(n):
    for k in n["kids"]:
        junta(k)
    nos.append(n)
junta(TI)
conj = {}
for n in nos:
    conj[id(n)] = frozenset(pontas(n))
linhas = []
for ge in sorted(por_genero):
    alvo = por_genero[ge] & set(pontas(TI))
    mono = any(conj[id(n)] == alvo for n in nos)
    print("   %-16s %3d pontas   %s" % (ge, len(alvo), "sim" if mono else "NAO"))
    linhas.append([ge, len(alvo), "sim" if mono else "nao"])

print("\n" + "=" * 68)
print("O CLADO MINIMO QUE CONTEM %s" % ", ".join(ALVOS))
print("=" * 68)
alvo_pontas = set()
for ge in ALVOS:
    alvo_pontas |= por_genero.get(ge, set())
alvo_pontas &= set(pontas(TI))
faltam = [ge for ge in ALVOS if not (por_genero.get(ge) or set()) & set(pontas(TI))]
if faltam:
    print("   ATENCAO: nao achei pontas para %s" % ", ".join(faltam))
if not alvo_pontas:
    sys.exit("Nenhuma ponta dos generos alvo na arvore.")
print("   pontas alvo: %d" % len(alvo_pontas))

mrca = min((n for n in nos if alvo_pontas <= conj[id(n)]),
           key=lambda n: len(conj[id(n)]))
dentro_mrca = conj[id(mrca)]
gens = Counter(GEN_DE_PONTA[p] for p in dentro_mrca)
extra = sorted(g for g in gens if g not in ALVOS)
print("   o clado minimo tem %d pontas, suporte do no: %s"
      % (len(dentro_mrca), mrca["nome"] or "(sem rotulo)"))
print("   generos dentro dele:")
for g, c in gens.most_common():
    print("      %-16s %3d pontas   %s" % (g, c, "ALVO" if g in ALVOS else "extra"))

linhas2 = [[g, c, "alvo" if g in ALVOS else "extra"] for g, c in gens.most_common()]
with open(os.path.join(SAIDA, "clado_minimo.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genero", "n_pontas", "papel"])
    for l in linhas2:
        w.writerow(l)
with open(os.path.join(SAIDA, "monofilia_generos.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genero", "n_pontas", "monofiletico"])
    for l in linhas:
        w.writerow(l)
print("   escrito: clado_minimo.tsv, monofilia_generos.tsv")

# irmao
pai = None
for n in nos:
    if any(k is mrca for k in n["kids"]):
        pai = n; break
if pai:
    irmaos = [k for k in pai["kids"] if k is not mrca]
    print("\n   grupo irmao do clado minimo:")
    for ir in irmaos:
        gi = Counter(GEN_DE_PONTA[p] for p in conj[id(ir)])
        print("      %s" % ", ".join("%s (%d)" % (g, c) for g, c in gi.most_common()))
    print("   suporte do no pai: %s" % (pai["nome"] or "(sem rotulo)"))

print("\n" + "=" * 68)
print("A TOPOLOGIA DENTRO DO CLADO MINIMO")
print("=" * 68)
print("   Se o genero que mantem o arranjo ancestral divergir ANTES dos")
print("   outros, um evento so, no ramo dos demais, explica tudo sem")
print("   reversao.  Se ele estiver aninhado entre eles, nao explica.\n")
def mostra(n, prof=0):
    pad = "   " + "   " * prof
    if not n["kids"]:
        ge = GEN_DE_PONTA.get(n["nome"], "?")
        print("%s%s  %s%s" % (pad, n["nome"][:28], ge, "  *" if ge in ALVOS else ""))
        return
    gi = Counter(GEN_DE_PONTA[p] for p in conj[id(n)] if p in GEN_DE_PONTA)
    comp = ", ".join("%s%s %d" % (g, "*" if g in ALVOS else "", c)
                     for g, c in gi.most_common())
    print("%s+- %-9s (%s)" % (pad, n["nome"] or "-", comp))
    for k in n["kids"]:
        mostra(k, prof + 1)
mostra(mrca)
print("\n   * = genero com a adjacencia hemA-hemB")
primeiro = None
if len(mrca["kids"]) == 2:
    for k in mrca["kids"]:
        gi = set(GEN_DE_PONTA[p] for p in conj[id(k)] if p in GEN_DE_PONTA)
        if gi and not (gi & set(ALVOS)):
            primeiro = sorted(gi)
    if primeiro:
        print("\n   O primeiro ramo a divergir e %s, sem nenhum alvo."
              % ", ".join(primeiro))
        print("   -> UM EVENTO SO, no ramo irmao, sem reversao.")
    else:
        print("\n   Os dois ramos basais contem generos com o rearranjo:")
        print("   ele NAO se explica por um evento unico nessa topologia.")

print("\n" + "=" * 68)
print("VEREDITO")
print("=" * 68)
if not extra:
    print("   O clado minimo contem EXATAMENTE os tres generos com o rearranjo.")
    print("   -> um evento so, herdado.  Pode ir para a Discussao assim.")
else:
    print("   O clado minimo traz tambem: %s" % ", ".join(extra))
    print("   Esses mantem o arranjo ancestral, entao o rearranjo nao e")
    print("   sinapomorfia limpa: ou houve reversao neles, ou o rearranjo")
    print("   aconteceu mais de uma vez.")
    print("   -> NAO escreva 'um evento so'.  Diga que os generos com o")
    print("      rearranjo nao formam um clado exclusivo.")
print("\n   confira o suporte do no antes de qualquer frase: um clado a 60/80")
print("   nao sustenta argumento de evento unico.")
print("\nTERMINOU")
