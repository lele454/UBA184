#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
completude_uba184.py  -  o mosaico e biologia ou e completude de MAG?

Todos os genomas sao >= 90% completos, mas 90% quer dizer que cerca de 10% dos
genes faltam por construcao. Um revisor vai perguntar se as 26 especies de mina
tem a via do heme porque a tem, ou porque seus MAGs sao mais completos. Este
script responde.

O QUE RODA SEMPRE (segundos)
  1. completude, contaminacao e tamanho por grupo de habitat, por genoma e por
     especie, com teste de permutacao
  2. riqueza total de KOs por especie em cada grupo            <- o decisivo
  3. correlacao entre a completude da especie e quantos dos 21 genes ela tem
  4. diferenca mina-resto dos 21 genes DENTRO de tercis de completude
  5. dentro de Lutacidiplasma: completude de mina contra nao-mina, e a via do
     heme nas duas

  O item 2 e o que fecha a questao. Se a completude explicasse o resultado, as
  especies de mina teriam mais genes EM GERAL. Se a riqueza total for igual e
  ainda assim o heme for exclusivo das minas, a completude nao serve de
  explicacao. O item 4 testa o mesmo de frente: se a diferenca aparece dentro
  de cada tercil de completude, ela nao vem da completude.

  Ha ainda um controle que nao precisa de conta nenhuma: tres dos 21 genes vao
  na direcao contraria, mais comuns fora das minas. Um vies de completude a
  favor da mina produz artefato numa direcao so, nunca nas duas.

O QUE RODA COM --refaz-teste (minutos)
  6. recalcula o estado de cada especie usando SO os genomas >= 95% completos e
     refaz o teste filogenetico inteiro sobre esse subconjunto.
     Antes disso roda um CONTROLE POSITIVO: o mesmo codigo, no conjunto
     completo, tem de reproduzir os genes robustos ja conhecidos. Se nao
     reproduzir, o script para e diz que a reimplementacao discorda da
     original, em vez de entregar um numero errado com cara de certo.

ENTRADAS
    08_genomica/genome_features.tsv, ko_hits.tsv.gz
    09_limiar/scores.tsv
    10_arvore_final/final_tips.tsv e a arvore
    14_juncao/verificacao_limiar_80.tsv

SAIDAS
    22_completude/  tabelas de tudo acima

COMO RODAR
    python3 completude_uba184.py                 so o barato
    python3 completude_uba184.py --refaz-teste   com o teste filogenetico
"""

import os, sys, csv, gzip, glob, math, random, re
from collections import defaultdict, Counter

try:
    import numpy as np
except ImportError:
    sys.exit("Falta numpy.  pip install numpy")

REFAZ = "--refaz-teste" in sys.argv
NSIM = 200000
for i, a in enumerate(sys.argv):
    if a == "--sim" and i + 1 < len(sys.argv):
        NSIM = int(sys.argv[i + 1])
NPERM = 10000
CORTE_ALTO = 95.0
JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
RAZAO_SIM, RAZAO_DUV = 1.00, 0.50
MIN_PRESENTE, MIN_AUSENTE = 5, 5
random.seed(20261230)
np.random.seed(20261230)

# --------------------------------------------------------------- pasta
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
        if all(os.path.isdir(os.path.join(c, a)) for a in ("08_genomica", "14_juncao")):
            return c
    sys.exit("Nao achei a pasta UBA184 com 08_genomica e 14_juncao dentro.")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)
SAIDA = os.path.join(RAIZ, "22_completude")
try:
    os.makedirs(SAIDA, exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "22_completude")
    os.makedirs(SAIDA, exist_ok=True)
    print("   aviso: gravando fora do projeto")
print("saida:", SAIDA)

def arq(*p):
    f = os.path.join(RAIZ, *p)
    if not os.path.exists(f):
        sys.exit("Falta o arquivo: %s" % f)
    return f

def escreve(nome, cabec, linhas):
    cam = os.path.join(SAIDA, nome)
    with open(cam, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cabec)
        for l in linhas:
            w.writerow(l)
    print("   escrito: %s  (%d linhas)" % (nome, len(linhas)))

# --------------------------------------------------------------- entradas
print("\n== lendo as entradas")
with open(arq("10_arvore_final", "final_tips.tsv")) as fh:
    tips = [r for r in csv.DictReader(fh, delimiter="\t") if r["gtdb_species"] != "outgroup"]
AMB = {r["gtdb_species"]: r["main_environment"] for r in tips}
PONTA = {r["gtdb_species"]: r.get("tip") or r.get("tip_label") or r.get("genome")
         for r in tips}

with open(arq("08_genomica", "genome_features.tsv")) as fh:
    gf = list(csv.DictReader(fh, delimiter="\t"))
cols = list(gf[0].keys())
def acha_col(padrao, obrig=True):
    for c in cols:
        if re.search(padrao, c, re.I):
            return c
    if obrig:
        sys.exit("Nao achei coluna /%s/ em genome_features.tsv.  Colunas: %s"
                 % (padrao, ", ".join(cols)))
    return None
C_COMP = acha_col(r"complet")
C_CONT = acha_col(r"contam")
C_TAM = acha_col(r"size|length|bases|bp", obrig=False)
print("   colunas: completude=%s  contaminacao=%s  tamanho=%s"
      % (C_COMP, C_CONT, C_TAM or "nenhuma"))

def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")

genomas = defaultdict(list)
COMP, CONT, TAM = {}, {}, {}
for r in gf:
    g = r["genome"]
    genomas[r["species"]].append(g)
    COMP[g] = num(r[C_COMP]); CONT[g] = num(r[C_CONT])
    TAM[g] = num(r[C_TAM]) if C_TAM else float("nan")
a, b = JUNTAR
if b in genomas:
    genomas[a] = sorted(set(genomas[a]) | set(genomas.pop(b)))
    AMB.pop(b, None); PONTA.pop(b, None)
ESPECIES = sorted(s for s in AMB if s in genomas)
TODOS_GEN = [g for s in ESPECIES for g in genomas[s]]
print("   especies: %d   genomas: %d" % (len(ESPECIES), len(TODOS_GEN)))

if max(COMP[g] for g in TODOS_GEN) <= 1.5:
    print("   aviso: completude parece estar em fracao; multiplicando por 100")
    for g in COMP:
        COMP[g] *= 100.0

razao = defaultdict(float)
with gzip.open(arq("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            v = float(r["ratio"])
        except (TypeError, ValueError):
            v = 1.0
        k = (r["ko"], r["genome"])
        if v > razao[k]:
            razao[k] = v
sc = os.path.join(RAIZ, "09_limiar", "scores.tsv")
if os.path.exists(sc):
    with open(sc) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                v = float(r["ratio"])
            except (TypeError, ValueError):
                continue
            k = (r["ko"], r["genome"])
            if v > razao[k]:
                razao[k] = v
else:
    print("   aviso: 09_limiar/scores.tsv nao encontrado; a chamada fica a bruta")
TODOS_KO = sorted(set(k for k, _ in razao))
print("   KOs no mapa: %d" % len(TODOS_KO))

ROBUSTOS = []
with open(arq("14_juncao", "verificacao_limiar_80.tsv")) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if (r.get("resiste_nas_duas") or "").strip() == "True":
            ROBUSTOS.append(r["ko"])
print("   genes robustos: %d" % len(ROBUSTOS))

HEME = ["K02492", "K01698", "K01749", "K01719", "K01599", "K01772"]

# --------------------------------------------------------------- estados
def estado_sp(ko, sp, so_genomas=None):
    gs = genomas[sp] if so_genomas is None else [g for g in genomas[sp] if g in so_genomas]
    if not gs:
        return None
    c = Counter()
    for g in gs:
        v = razao.get((ko, g), 0.0)
        c["sim" if v >= RAZAO_SIM else ("duv" if v >= RAZAO_DUV else "nao")] += 1
    m = max(c.values()); venc = [k for k, x in c.items() if x == m]
    return venc[0] if len(venc) == 1 else "duv"

def classe(r):
    rl = (r or "").lower()
    if "mine" in rl or "acid" in rl or "tailing" in rl: return "mine"
    if rl.strip() == "soil": return "soil"
    if "peat" in rl or "bog" in rl or "fen" in rl: return "peat"
    return "other"
GRUPO = {s: classe(AMB[s]) for s in ESPECIES}
NOMES_GRUPO = ["mine", "soil", "peat", "other"]
print("\n== habitat")
for r in sorted(set(AMB.values())):
    print("   %-28s -> %s" % (r, classe(r)))
cnt = Counter(GRUPO.values())
print("   " + ", ".join("%s %d" % (g, cnt.get(g, 0)) for g in NOMES_GRUPO))
if not cnt.get("mine"):
    sys.exit("Nenhuma especie caiu no grupo de mina; confira os rotulos acima.")

def genero(sp):
    t = sp.replace("s__", "").split()
    return t[0] if t else sp
GEN_MAIOR = Counter(genero(s) for s in ESPECIES).most_common(1)[0][0]
print("   genero mais rico (Lutacidiplasma): %s  com %d especies"
      % (GEN_MAIOR, sum(1 for s in ESPECIES if genero(s) == GEN_MAIOR)))

# --------------------------------------------------------------- utilidades
def mediana(v):
    v = sorted(x for x in v if x == x)
    if not v:
        return float("nan")
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0

def quartis(v):
    v = sorted(x for x in v if x == x)
    if not v:
        return (float("nan"),) * 3
    def q(p):
        k = (len(v) - 1) * p
        f, c = math.floor(k), math.ceil(k)
        return v[int(k)] if f == c else v[f] * (c - k) + v[c] * (k - f)
    return q(0.25), q(0.5), q(0.75)

def perm_medianas(a, b, n=NPERM):
    """P bilateral para a diferenca de medianas, por permutacao"""
    a = [x for x in a if x == x]; b = [x for x in b if x == x]
    if not a or not b:
        return float("nan"), float("nan")
    obs = mediana(a) - mediana(b)
    todos = a + b; na = len(a); k = 0
    for _ in range(n):
        random.shuffle(todos)
        if abs(mediana(todos[:na]) - mediana(todos[na:])) >= abs(obs) - 1e-12:
            k += 1
    return obs, (k + 1) / (n + 1)

def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 0.0
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)

def benjamini_hochberg(ps):
    n = len(ps)
    ordem = sorted(range(n), key=lambda i: ps[i])
    q = [0.0] * n; menor = 1.0
    for pos in range(n - 1, -1, -1):
        i = ordem[pos]
        v = ps[i] * n / (pos + 1)
        menor = min(menor, v)
        q[i] = min(1.0, menor)
    return q

# ====================================================== 1. completude
print("\n" + "=" * 68)
print("1. COMPLETUDE, CONTAMINACAO E TAMANHO POR GRUPO")
print("=" * 68)

comp_sp = {s: mediana([COMP[g] for g in genomas[s]]) for s in ESPECIES}
cont_sp = {s: mediana([CONT[g] for g in genomas[s]]) for s in ESPECIES}
tam_sp = {s: mediana([TAM[g] for g in genomas[s]]) for s in ESPECIES}

linhas = []
for rotulo, valor, por_genoma in (("completude", COMP, True), ("completude", comp_sp, False),
                                  ("contaminacao", CONT, True), ("contaminacao", cont_sp, False),
                                  ("tamanho", TAM, True), ("tamanho", tam_sp, False)):
    if rotulo == "tamanho" and not C_TAM:
        continue
    unidade = "genoma" if por_genoma else "especie"
    print("\n   %s, por %s" % (rotulo, unidade))
    print("   %-8s %4s %9s %9s %9s %9s %9s" % ("grupo", "n", "min", "q1", "mediana", "q3", "max"))
    porgrupo = {}
    for g in NOMES_GRUPO:
        if por_genoma:
            v = [valor[x] for s in ESPECIES if GRUPO[s] == g for x in genomas[s]]
        else:
            v = [valor[s] for s in ESPECIES if GRUPO[s] == g]
        v = [x for x in v if x == x]
        porgrupo[g] = v
        if not v:
            continue
        q1, md, q3 = quartis(v)
        print("   %-8s %4d %9.2f %9.2f %9.2f %9.2f %9.2f"
              % (g, len(v), min(v), q1, md, q3, max(v)))
        linhas.append([rotulo, unidade, g, len(v), "%.4g" % min(v), "%.4g" % q1,
                       "%.4g" % md, "%.4g" % q3, "%.4g" % max(v)])
    mina = porgrupo["mine"]
    resto = [x for g in NOMES_GRUPO if g != "mine" for x in porgrupo[g]]
    d, p = perm_medianas(mina, resto)
    print("   mina menos resto: %+.3f   P = %.4f  (permutacao, %d)" % (d, p, NPERM))
    linhas.append([rotulo, unidade, "mina_menos_resto", len(mina) + len(resto),
                   "%.4g" % d, "", "", "", "P=%.4g" % p])
escreve("completude_por_grupo.tsv",
        ["medida", "unidade", "grupo", "n", "min", "q1", "mediana", "q3", "max"], linhas)

# ====================================================== 2. riqueza de KOs
print("\n" + "=" * 68)
print("2. RIQUEZA TOTAL DE KOs POR ESPECIE  <- o controle decisivo")
print("=" * 68)
print("   Se a completude explicasse o resultado, a mina teria mais genes em geral.")

riqueza = {}
for s in ESPECIES:
    n = 0
    for ko in TODOS_KO:
        if estado_sp(ko, s) == "sim":
            n += 1
    riqueza[s] = n
print("\n   %-8s %4s %9s %9s %9s" % ("grupo", "n", "min", "mediana", "max"))
linhas = []
for g in NOMES_GRUPO:
    v = [riqueza[s] for s in ESPECIES if GRUPO[s] == g]
    if not v:
        continue
    print("   %-8s %4d %9d %9.1f %9d" % (g, len(v), min(v), mediana(v), max(v)))
    linhas.append([g, len(v), min(v), "%.1f" % mediana(v), max(v)])
rm = [riqueza[s] for s in ESPECIES if GRUPO[s] == "mine"]
rr = [riqueza[s] for s in ESPECIES if GRUPO[s] != "mine"]
d, p = perm_medianas(rm, rr)
print("   mina menos resto: %+.1f KOs   P = %.4f" % (d, p))
linhas.append(["mina_menos_resto", len(rm) + len(rr), "%.1f" % d, "P=%.4g" % p, ""])
escreve("riqueza_ko_por_grupo.tsv", ["grupo", "n", "min", "mediana", "max"], linhas)

print("\n   leitura: se P acima for alto e a diferenca pequena, a mina NAO tem")
print("   mais genes em geral, e a completude nao explica os 21 genes.")

# ====================================================== 3. correlacao
print("\n" + "=" * 68)
print("3. COMPLETUDE CONTRA NUMERO DOS 21 GENES PRESENTES")
print("=" * 68)
n21 = {s: sum(1 for ko in ROBUSTOS if estado_sp(ko, s) == "sim") for s in ESPECIES}
x = np.array([comp_sp[s] for s in ESPECIES]); y = np.array([n21[s] for s in ESPECIES])
ok = ~np.isnan(x)
r = float(np.corrcoef(x[ok], y[ok])[0, 1])
print("   r de Pearson, todas as especies: %+.3f" % r)
for g in NOMES_GRUPO:
    idx = [i for i, s in enumerate(ESPECIES) if GRUPO[s] == g and comp_sp[s] == comp_sp[s]]
    if len(idx) > 3:
        rg = float(np.corrcoef(x[idx], y[idx])[0, 1])
        print("   r dentro de %-8s (n=%2d): %+.3f" % (g, len(idx), rg))
rx = np.array([comp_sp[s] for s in ESPECIES]); ry = np.array([riqueza[s] for s in ESPECIES])
print("   r entre completude e riqueza total de KOs: %+.3f"
      % float(np.corrcoef(rx[ok], ry[ok])[0, 1]))
escreve("completude_vs_genes.tsv",
        ["especie", "grupo", "genero", "completude", "n_dos_21", "riqueza_ko"],
        [[s, GRUPO[s], genero(s), "%.2f" % comp_sp[s], n21[s], riqueza[s]] for s in ESPECIES])

# ====================================================== 4. tercis
print("\n" + "=" * 68)
print("4. DIFERENCA MINA MENOS RESTO DENTRO DE TERCIS DE COMPLETUDE")
print("=" * 68)
print("   Se a diferenca aparece dentro de cada tercil, nao vem da completude.")
vals = sorted(comp_sp[s] for s in ESPECIES if comp_sp[s] == comp_sp[s])
c1, c2 = vals[len(vals) // 3], vals[2 * len(vals) // 3]
def tercil(s):
    v = comp_sp[s]
    return 0 if v < c1 else (1 if v < c2 else 2)
print("   cortes: %.2f  e  %.2f" % (c1, c2))
for t in range(3):
    ss = [s for s in ESPECIES if tercil(s) == t]
    print("   tercil %d: %2d especies, %2d de mina" % (t + 1, len(ss),
          sum(1 for s in ss if GRUPO[s] == "mine")))

linhas = []
print("\n   %-8s %18s %18s %18s  %s" % ("gene", "tercil 1", "tercil 2", "tercil 3", "direcao"))
for ko in ROBUSTOS:
    campos, dirs = [], []
    for t in range(3):
        sm = [s for s in ESPECIES if tercil(s) == t and GRUPO[s] == "mine"]
        sr = [s for s in ESPECIES if tercil(s) == t and GRUPO[s] != "mine"]
        if not sm or not sr:
            campos.append("      (sem par)   "); dirs.append(0); continue
        pm = sum(1 for s in sm if estado_sp(ko, s) == "sim") / len(sm)
        pr = sum(1 for s in sr if estado_sp(ko, s) == "sim") / len(sr)
        campos.append("%4.2f-%4.2f=%+5.2f n%2d/%2d" % (pm, pr, pm - pr, len(sm), len(sr)))
        dirs.append(1 if pm > pr else (-1 if pm < pr else 0))
    uteis = [d for d in dirs if d != 0]
    veredito = "todos iguais" if uteis and len(set(uteis)) == 1 else "DISCORDAM"
    print("   %-8s %s %s %s  %s" % (ko, campos[0], campos[1], campos[2], veredito))
    linhas.append([ko] + campos + [veredito])
escreve("tercis_completude.tsv", ["ko", "tercil1", "tercil2", "tercil3", "veredito"], linhas)

# ====================================================== 5. Lutacidiplasma
print("\n" + "=" * 68)
print("5. DENTRO DE LUTACIDIPLASMA")
print("=" * 68)
luta = [s for s in ESPECIES if genero(s) == GEN_MAIOR]
lm = [s for s in luta if GRUPO[s] == "mine"]
ln = [s for s in luta if GRUPO[s] != "mine"]
print("   %d especies: %d de mina, %d de outros habitats" % (len(luta), len(lm), len(ln)))
d, p = perm_medianas([comp_sp[s] for s in lm], [comp_sp[s] for s in ln])
print("   completude mediana  mina %.2f   nao-mina %.2f   diferenca %+.2f  P = %.4f"
      % (mediana([comp_sp[s] for s in lm]), mediana([comp_sp[s] for s in ln]), d, p))
d, p = perm_medianas([riqueza[s] for s in lm], [riqueza[s] for s in ln])
print("   riqueza de KOs      mina %.0f   nao-mina %.0f   diferenca %+.1f  P = %.4f"
      % (mediana([riqueza[s] for s in lm]), mediana([riqueza[s] for s in ln]), d, p))

print("\n   via do heme, numero dos 6 genes presentes por especie")
linhas = []
for rot, ss in (("mina", lm), ("nao-mina", ln)):
    c = Counter(sum(1 for ko in HEME if estado_sp(ko, s) == "sim") for s in ss)
    print("   %-9s %s" % (rot, "  ".join("%d genes: %d sp" % (k, c[k]) for k in sorted(c, reverse=True))))
    inteiras = c.get(6, 0)
    lo, hi = wilson(inteiras, len(ss))
    print("             via completa em %d de %d  (%.0f%%, IC95 %.0f a %.0f%%)"
          % (inteiras, len(ss), 100 * inteiras / len(ss), 100 * lo, 100 * hi))
    for s in ss:
        linhas.append([s, rot, "%.2f" % comp_sp[s], riqueza[s],
                       sum(1 for ko in HEME if estado_sp(ko, s) == "sim")])
escreve("lutacidiplasma_heme.tsv",
        ["especie", "grupo", "completude", "riqueza_ko", "genes_heme_de_6"], linhas)

print("\n   leitura: se as duas metades tem completude igual e so a de mina tem")
print("   a via inteira, o mosaico do solo e biologia.")

# ====================================================== 6. refaz o teste
if not REFAZ:
    print("\n" + "=" * 68)
    print("Para refazer o teste filogenetico so com genomas >= %.0f%%:" % CORTE_ALTO)
    print("    python3 completude_uba184.py --refaz-teste")
    print("=" * 68)
    print("\nTERMINOU")
    sys.exit(0)

print("\n" + "=" * 68)
print("6. TESTE FILOGENETICO SO COM GENOMAS >= %.0f%% COMPLETOS" % CORTE_ALTO)
print("=" * 68)

# ---- arvore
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
            pos[0] += 1  # fecha )
        i = pos[0]
        while pos[0] < len(txt) and txt[pos[0]] not in ",():":
            pos[0] += 1
        rotulo = txt[i:pos[0]].strip().strip("'\"")
        bl = 0.0
        if pos[0] < len(txt) and txt[pos[0]] == ":":
            pos[0] += 1; j = pos[0]
            while pos[0] < len(txt) and (txt[pos[0]].isdigit() or txt[pos[0]] in ".eE-+"):
                pos[0] += 1
            try:
                bl = float(txt[j:pos[0]])
            except ValueError:
                bl = 0.0
        return {"kids": kids, "nome": rotulo, "bl": bl}
    return no()

arvore = le_newick(open(ARV).read())

def pontas(n):
    if not n["kids"]:
        return [n]
    out = []
    for k in n["kids"]:
        out += pontas(k)
    return out

# ponta -> especie
PONTA_SP = {}
for s in ESPECIES:
    p = PONTA.get(s)
    if p:
        PONTA_SP[p] = s
achadas = [t for t in pontas(arvore) if t["nome"] in PONTA_SP]
if len(achadas) < len(ESPECIES) * 0.9:
    # tenta casar por prefixo de acesso
    mapa = {}
    for t in pontas(arvore):
        for s in ESPECIES:
            p = PONTA.get(s) or ""
            if p and (t["nome"].startswith(p) or p.startswith(t["nome"])):
                mapa[t["nome"]] = s
    PONTA_SP = mapa
    achadas = [t for t in pontas(arvore) if t["nome"] in PONTA_SP]
print("   pontas casadas com especies: %d de %d" % (len(achadas), len(ESPECIES)))
if len(achadas) < len(ESPECIES) * 0.9:
    sys.exit("Nao consegui casar as pontas da arvore com as especies; pare aqui.")

def poda(n, manter):
    """devolve uma copia so com as pontas em manter, somando ramos de grau 2"""
    if not n["kids"]:
        return dict(n) if n["nome"] in manter else None
    filhos = [poda(k, manter) for k in n["kids"]]
    filhos = [f for f in filhos if f]
    if not filhos:
        return None
    if len(filhos) == 1:
        f = filhos[0]; f["bl"] += n["bl"]; return f
    return {"kids": filhos, "nome": n["nome"], "bl": n["bl"]}

T = poda(arvore, set(PONTA_SP))
NOS = []
def junta(n):
    for k in n["kids"]:
        junta(k)
    NOS.append(n)
junta(T)
PONTAS = [n for n in NOS if not n["kids"]]
print("   arvore podada: %d pontas, %d nos" % (len(PONTAS), len(NOS)))

def nelder_mead(f, x0, passo=0.5, xtol=1e-4, ftol=1e-6, maxit=600):
    n = len(x0)
    sx = [list(x0)]
    for i in range(n):
        p = list(x0); p[i] += passo; sx.append(p)
    sf = [f(p) for p in sx]
    for _ in range(maxit):
        o = sorted(range(n + 1), key=lambda i: sf[i])
        sx = [sx[i] for i in o]; sf = [sf[i] for i in o]
        if (max(max(abs(sx[i][j] - sx[0][j]) for j in range(n)) for i in range(1, n + 1)) < xtol
                and abs(sf[-1] - sf[0]) < ftol):
            break
        cen = [sum(sx[i][j] for i in range(n)) / n for j in range(n)]
        ref = [cen[j] + (cen[j] - sx[-1][j]) for j in range(n)]
        fr = f(ref)
        if fr < sf[0]:
            exp = [cen[j] + 2 * (cen[j] - sx[-1][j]) for j in range(n)]
            fe = f(exp)
            sx[-1], sf[-1] = (exp, fe) if fe < fr else (ref, fr)
        elif fr < sf[-2]:
            sx[-1], sf[-1] = ref, fr
        else:
            con = [cen[j] + 0.5 * (sx[-1][j] - cen[j]) for j in range(n)]
            fc = f(con)
            if fc < sf[-1]:
                sx[-1], sf[-1] = con, fc
            else:
                for i in range(1, n + 1):
                    sx[i] = [sx[0][j] + 0.5 * (sx[i][j] - sx[0][j]) for j in range(n)]
                    sf[i] = f(sx[i])
    o = min(range(n + 1), key=lambda i: sf[i])
    return sx[o], sf[o]

def matriz_P(q01, q10, t):
    s = q01 + q10
    if s <= 0 or t <= 0:
        return np.array([[1.0, 0.0], [0.0, 1.0]])
    e = math.exp(-s * t)
    pi0, pi1 = q10 / s, q01 / s
    return np.array([[pi0 + pi1 * e, pi1 * (1 - e)],
                     [pi0 * (1 - e), pi1 + pi0 * e]])

def neg_lnL(th, obs):
    q01, q10 = math.exp(th[0]), math.exp(th[1])
    if not (1e-8 < q01 < 1e4 and 1e-8 < q10 < 1e4):
        return 1e18
    L = {}
    for n in NOS:
        if not n["kids"]:
            v = obs.get(n["nome"])
            L[id(n)] = np.array([1.0, 1.0]) if v is None else (
                np.array([1.0, 0.0]) if v == 0 else np.array([0.0, 1.0]))
        else:
            v = np.ones(2)
            for k in n["kids"]:
                v = v * (matriz_P(q01, q10, max(k["bl"], 1e-9)) @ L[id(k)])
            L[id(n)] = v
    raiz = L[id(T)]
    tot = 0.5 * raiz[0] + 0.5 * raiz[1]
    return 1e18 if tot <= 0 else -math.log(tot)

def ajusta(obs):
    melhor = (1e18, None)
    for g in ([-2.0, -2.0], [-4.0, -1.0], [-1.0, -4.0], [0.0, 0.0]):
        x, v = nelder_mead(lambda th: neg_lnL(th, obs), g)
        if v < melhor[0]:
            melhor = (v, (math.exp(x[0]), math.exp(x[1])))
    return melhor[1]

ORDEM_DESC = list(reversed(NOS))   # raiz primeiro
def simula(q01, q10, n):
    est = {}
    est[id(T)] = (np.random.random(n) < 0.5).astype(np.int8)
    for no in ORDEM_DESC:
        for k in no["kids"]:
            P = matriz_P(q01, q10, max(k["bl"], 1e-9))
            pai = est[id(no)]
            u = np.random.random(n)
            novo = np.where(pai == 0, (u < P[0, 1]).astype(np.int8),
                            (u >= P[1, 0]).astype(np.int8))
            est[id(k)] = novo
    return np.vstack([est[id(t)] for t in PONTAS])   # pontas x n

def roda_teste(estados, rotulo, nsim):
    """estados: {especie: 0/1/None}.  Devolve {ko: ...} para os KOs testaveis."""
    sp_ponta = [PONTA_SP[t["nome"]] for t in PONTAS]
    mina = np.array([GRUPO[s] == "mine" for s in sp_ponta])
    luta = np.array([genero(s) == GEN_MAIOR for s in sp_ponta])
    out = {}
    kos = sorted(estados)
    print("   [%s] %d genes testaveis, %d simulacoes cada" % (rotulo, len(kos), nsim))
    for i, ko in enumerate(kos):
        v = estados[ko]
        obs_t = np.array([v.get(s, None) for s in sp_ponta], dtype=object)
        conhecido = np.array([x is not None for x in obs_t])
        y = np.array([1 if x == 1 else 0 for x in obs_t])
        obs = {t["nome"]: v.get(PONTA_SP[t["nome"]]) for t in PONTAS}
        q01, q10 = ajusta(obs)
        m = conhecido & mina; r = conhecido & ~mina
        if m.sum() == 0 or r.sum() == 0:
            continue
        d_obs = y[m].mean() - y[r].mean()
        sim = simula(q01, q10, nsim)                     # pontas x nsim
        dm = sim[m].mean(axis=0) - sim[r].mean(axis=0)
        p = (np.sum(np.abs(dm) >= abs(d_obs) - 1e-12) + 1) / (nsim + 1)
        ml = conhecido & mina & luta; rl = conhecido & ~mina & luta
        d_luta = (y[ml].mean() - y[rl].mean()) if ml.sum() and rl.sum() else float("nan")
        out[ko] = {"d": d_obs, "p": p, "d_luta": d_luta,
                   "n_mina": int(m.sum()), "n_resto": int(r.sum()),
                   "k_mina": int(y[m].sum()), "k_resto": int(y[r].sum())}
        if (i + 1) % 50 == 0:
            print("      %d / %d" % (i + 1, len(kos)))
    ps = [out[k]["p"] for k in sorted(out)]
    qs = benjamini_hochberg(ps)
    for k, q in zip(sorted(out), qs):
        out[k]["q"] = q
    return out

def monta_estados(so_genomas):
    est = {}
    for ko in TODOS_KO:
        v = {}
        for s in ESPECIES:
            e = estado_sp(ko, s, so_genomas)
            v[s] = None if e is None else (1 if e == "sim" else 0)
        conhecidos = [x for x in v.values() if x is not None]
        if sum(conhecidos) >= MIN_PRESENTE and len(conhecidos) - sum(conhecidos) >= MIN_AUSENTE:
            est[ko] = v
    return est

print("\n   -- CONTROLE POSITIVO: o mesmo codigo no conjunto completo")
est_todos = monta_estados(None)
print("   genes testaveis no conjunto completo: %d" % len(est_todos))
res_todos = roda_teste(est_todos, "completo", max(20000, NSIM // 10))
recuperados = [k for k in ROBUSTOS if k in res_todos and res_todos[k]["q"] < 0.05]
print("\n   dos %d robustos conhecidos, a reimplementacao recupera %d a q < 0,05"
      % (len(ROBUSTOS), len(recuperados)))
faltando = [k for k in ROBUSTOS if k not in recuperados]
if faltando:
    print("   nao recuperados: %s" % ", ".join(faltando))
if len(recuperados) < 0.8 * len(ROBUSTOS):
    escreve("controle_positivo_falhou.tsv",
            ["ko", "d", "p", "q"],
            [[k, "%.4f" % res_todos[k]["d"], "%.3g" % res_todos[k]["p"],
              "%.3g" % res_todos[k]["q"]] for k in sorted(res_todos) if k in ROBUSTOS])
    sys.exit("\nPARE: a reimplementacao do teste nao reproduz o resultado original.\n"
             "Nao confie no item 6.  Os itens 1 a 5 acima continuam validos.")
print("   controle positivo ok")

altos = set(g for g in TODOS_GEN if COMP[g] >= CORTE_ALTO)
sp_sobrevive = [s for s in ESPECIES if any(g in altos for g in genomas[s])]
print("\n   -- subconjunto >= %.0f%%: %d de %d genomas, %d de %d especies"
      % (CORTE_ALTO, len(altos), len(TODOS_GEN), len(sp_sobrevive), len(ESPECIES)))
print("      de mina: %d   de outros: %d"
      % (sum(1 for s in sp_sobrevive if GRUPO[s] == "mine"),
         sum(1 for s in sp_sobrevive if GRUPO[s] != "mine")))
est_altos = monta_estados(altos)
res_altos = roda_teste(est_altos, ">=%.0f%%" % CORTE_ALTO, NSIM)

print("\n   %-8s %7s %7s %9s   %7s %7s %9s   %s"
      % ("gene", "d_tudo", "q_tudo", "n mina", "d_alto", "q_alto", "n mina", "veredito"))
linhas = []
sobrevivem = 0
for ko in ROBUSTOS:
    a_ = res_todos.get(ko); b_ = res_altos.get(ko)
    if not b_:
        print("   %-8s  deixa de ser testavel no subconjunto" % ko)
        linhas.append([ko, "", "", "", "", "", "", "nao testavel"])
        continue
    ok = b_["q"] < 0.05 and a_ and a_["d"] * b_["d"] > 0
    sobrevivem += ok
    print("   %-8s %+7.3f %7.4f %4d/%-4d  %+7.3f %7.4f %4d/%-4d   %s"
          % (ko, a_["d"] if a_ else float("nan"), a_["q"] if a_ else float("nan"),
             a_["k_mina"] if a_ else 0, a_["n_mina"] if a_ else 0,
             b_["d"], b_["q"], b_["k_mina"], b_["n_mina"],
             "sobrevive" if ok else "CAI"))
    linhas.append([ko, "%+.4f" % a_["d"] if a_ else "", "%.4g" % a_["q"] if a_ else "",
                   "%d/%d" % (a_["k_mina"], a_["n_mina"]) if a_ else "",
                   "%+.4f" % b_["d"], "%.4g" % b_["q"],
                   "%d/%d" % (b_["k_mina"], b_["n_mina"]),
                   "sobrevive" if ok else "cai"])
escreve("teste_so_genomas_completos.tsv",
        ["ko", "d_todos", "q_todos", "mina_todos", "d_altos", "q_altos", "mina_altos",
         "veredito"], linhas)
print("\n   dos %d robustos, %d sobrevivem so com genomas >= %.0f%% completos"
      % (len(ROBUSTOS), sobrevivem, CORTE_ALTO))
print("\nTERMINOU")
