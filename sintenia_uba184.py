#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sintenia_uba184.py  (segunda versao)

Mesmo teste de sintenia da primeira versao, com tres acrescimos:

1. POSICAO DOS AGLOMERADOS. Agora sai o gene inicial e o final de cada
   aglomerado, nao so o span. Sem isso nao da para medir a distancia entre
   dois aglomerados no mesmo contig.

2. DISTANCIA ENTRE O COMPLEXO I E A HIDROGENASE-4. Nos genomas em que os dois
   dividem contig, quantos genes os separam. Se forem vizinhos, nao sao dois
   complexos: sao um so, uma hidrogenase de membrana, e o nome muda no artigo.

3. PAR ADJACENTE, e nao so aglomerado de 3. Conjuntos em que apenas duas
   subunidades tem algum acerto - a citocromo c oxidase aa3, o citocromo bd -
   nunca poderiam atingir o corte de 3 subunidades. Para eles conta a
   adjacencia do par, e o resumo agora traz as duas contagens, com o genero de
   cada genoma em que o par aparece.

4. GENES DO ARQUELO POR GENERO, para dizer com nome e sobrenome quais
   linhagens mantem filamento e motor.

As salvaguardas continuam: nulo por permutacao, a ATP sintase A/V como
controle positivo e genes dispersos como controle negativo.

COMO RODAR
    python3 sintenia_uba184.py
"""

import os, sys, csv, gzip, zipfile, random
from collections import defaultdict, Counter

JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
AMB_MINA = "acid mine / tailings"
VIZINHO = 5
NPERM = 1000
SEMENTE = 20261230

CONJUNTOS = {
 "Complexo I, modulo de membrana (A B C D H I J)":
   ["K00330","K00331","K00332","K00333","K00337","K00338","K00339"],
 "Complexo I, modulo de NADH (E F G)":
   ["K00334","K00335","K00336"],
 "Citocromo c oxidase aa3":
   ["K02274","K02275","K02276","K02277"],
 "Citocromo c oxidase cbb3":
   ["K00404","K00405","K00406","K00407"],
 "Complexo III (bc1)":
   ["K00411","K00412","K00413"],
 "Citocromo bd":
   ["K00425","K00426","K22501"],
 "Hidrogenase-4":
   ["K12136","K12137","K12138","K12139","K12140","K12141","K12142","K12143","K12144"],
 "sHdr":
   ["K28385","K28386","K28387"],
 "Maturacao de hidrogenase (Hyp)":
   ["K04651","K04652","K04653","K04654","K04655","K04656"],
 "ATP sintase A/V (CONTROLE POSITIVO)":
   ["K02117","K02118","K02119","K02120","K02121","K02122","K02123","K02124"],
 "Genes dispersos (CONTROLE NEGATIVO)":
   ["K04077","K01689","K00927","K01803","K01902"],
}
ARQUELO = {"K07325": "FlaB, filamento", "K07327": "FlaD", "K07328": "FlaE",
           "K07329": "FlaF", "K07330": "FlaG", "K07331": "FlaH",
           "K07332": "FlaI, ATPase", "K07333": "FlaJ, plataforma",
           "K07991": "FlaK, peptidase", "K23255": "PilA do pilus tipo IV"}
PAR_NUO = "Complexo I, modulo de membrana (A B C D H I J)"
PAR_HID = "Hidrogenase-4"

def achar_raiz():
    alvos = ("08_genomica", "17_desempate")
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
        if all(os.path.isdir(os.path.join(c, a)) for a in alvos):
            return c
    sys.exit("Nao achei a pasta UBA184 com 08_genomica e 17_desempate dentro.")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)
SAIDA = os.path.join(RAIZ, "18_sintenia")
try:
    os.makedirs(SAIDA, exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "18_sintenia")
    os.makedirs(SAIDA, exist_ok=True)
    print("   aviso: gravando fora do projeto")
print("saida:", SAIDA)

print("\n== lendo as entradas")
with open(os.path.join(RAIZ, "10_arvore_final", "final_tips.tsv")) as fh:
    tips = [r for r in csv.DictReader(fh, delimiter="\t") if r["gtdb_species"] != "outgroup"]
GEN = {r["gtdb_species"]: r["gtdb_genus"] for r in tips}
AMB = {r["gtdb_species"]: r["main_environment"] for r in tips}
with open(os.path.join(RAIZ, "08_genomica", "genome_features.tsv")) as fh:
    gfeat = list(csv.DictReader(fh, delimiter="\t"))
genomas = defaultdict(list)
for r in gfeat:
    genomas[r["species"]].append(r["genome"])
a, b = JUNTAR
if b in genomas:
    genomas[a] = sorted(set(genomas[a]) | set(genomas.pop(b)))
    GEN.pop(b, None); AMB.pop(b, None)
ESPECIES = [s for s in GEN if s in genomas]
ESPECIE_DO_GENOMA = {g: s for s in ESPECIES for g in genomas[s]}

def parte(prot):
    if "_" not in prot:
        return None, None
    c, _, n = prot.rpartition("_")
    try:
        return c, int(n)
    except ValueError:
        return None, None

pos_acima = defaultdict(list); todos_genes = defaultdict(set)
with gzip.open(os.path.join(RAIZ, "08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        c, n = parte(r["protein"])
        if c is None:
            continue
        pos_acima[(r["genome"], r["ko"])].append((c, n))
        todos_genes[(r["genome"], c)].add(n)
pos_cand = defaultdict(list)
arq = os.path.join(RAIZ, "17_desempate", "duvidas_por_proteina.tsv")
if not os.path.exists(arq):
    sys.exit("Falta %s." % arq)
with open(arq) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r.get("categoria") != "candidata":
            continue
        c, n = parte(r["proteina"])
        if c is None:
            continue
        pos_cand[(r["genoma"], r["ko"])].append((c, n))
        todos_genes[(r["genoma"], c)].add(n)
print("   genes posicionados: %d acima do limiar, %d candidatas"
      % (sum(len(v) for v in pos_acima.values()), sum(len(v) for v in pos_cand.values())))

def membros(g, kos):
    out = []
    for ko in kos:
        for c, n in pos_acima.get((g, ko), []):
            out.append((c, n, ko, True))
        for c, n in pos_cand.get((g, ko), []):
            out.append((c, n, ko, False))
    return out

def aglomerados(itens):
    """todos os aglomerados: (n_subunidades, n_genes, contig, inicio, fim, grupo)"""
    porc = defaultdict(list)
    for c, n, ko, ac in itens:
        porc[c].append((n, ko, ac))
    saida = []
    for c, lst in porc.items():
        lst.sort()
        grupo = [lst[0]]
        for atual in lst[1:]:
            if atual[0] - grupo[-1][0] <= VIZINHO + 1:
                grupo.append(atual)
            else:
                saida.append((len({x[1] for x in grupo}), len(grupo), c,
                              grupo[0][0], grupo[-1][0], list(grupo)))
                grupo = [atual]
        saida.append((len({x[1] for x in grupo}), len(grupo), c,
                      grupo[0][0], grupo[-1][0], list(grupo)))
    saida.sort(reverse=True)
    return saida

def maior(itens):
    ag = aglomerados(itens)
    return ag[0] if ag else (0, 0, "", 0, 0, [])

rng = random.Random(SEMENTE)
def nulo(g, n_genes, n_sub_obs):
    contigs = [(c, sorted(v)) for (gg, c), v in todos_genes.items() if gg == g and len(v) >= 2]
    if not contigs or n_genes < 2:
        return 1.0
    pesos = [len(v) for _, v in contigs]; total = sum(pesos)
    acum, s = [], 0
    for p in pesos:
        s += p; acum.append(s / total)
    suc = 0
    for _ in range(NPERM):
        sort = defaultdict(list)
        for i in range(n_genes):
            u = rng.random()
            j = next(k for k, x in enumerate(acum) if u <= x)
            c, idx = contigs[j]
            sort[c].append((rng.choice(idx), "s%d" % i, False))
        itens = [(c, n, ko, ac) for c, lst in sort.items() for n, ko, ac in lst]
        if maior(itens)[0] >= n_sub_obs:
            suc += 1
    return (suc + 1) / (NPERM + 1)

print("\n== agrupando")
linhas, resumo, exemplos = [], [], []
melhor_do_conjunto = {}
for nome, kos in CONJUNTOS.items():
    com3, com2, mistos, ps, detalhe = 0, 0, 0, [], []
    generos_par = Counter()
    sub_com_acerto = {ko for ko in kos
                      if any(pos_acima.get((g, ko)) or pos_cand.get((g, ko))
                             for g in ESPECIE_DO_GENOMA)}
    for g in sorted(ESPECIE_DO_GENOMA):
        itens = membros(g, kos)
        if not itens:
            continue
        nsub, ngen, contig, ini, fim, grupo = maior(itens)
        acima = sorted({x[1] for x in grupo if x[2]})
        abaixo = sorted({x[1] for x in grupo if not x[2]})
        misto = bool(acima) and bool(abaixo)
        sp = ESPECIE_DO_GENOMA[g]
        linhas.append([nome, g, sp, GEN[sp], len({x[2] for x in itens}), nsub, ngen,
                       contig, ini, fim, fim - ini + 1, "sim" if misto else "nao",
                       ";".join(acima), ";".join(abaixo)])
        if nsub >= 3:
            com3 += 1
            if misto:
                mistos += 1
            detalhe.append((nsub, ngen, g, contig, grupo))
        if nsub >= 2:
            com2 += 1
            generos_par[GEN[sp]] += 1
        melhor_do_conjunto[(nome, g)] = (contig, ini, fim)
    if detalhe:
        detalhe.sort(reverse=True)
        for nsub, ngen, g, contig, grupo in detalhe[:3]:
            for n, ko, ac in sorted(grupo):
                exemplos.append([nome, g, GEN[ESPECIE_DO_GENOMA[g]], contig, n, ko,
                                 "acima do limiar" if ac else "candidata"])
            ps.append(nulo(g, len(membros(g, kos)), nsub))
    resumo.append([nome, len(kos), len(sub_com_acerto), com3, com2, mistos,
                   "%.4f" % (sum(ps) / len(ps)) if ps else "",
                   "; ".join("%s %d" % (k, v) for k, v in generos_par.most_common(4))])

with open(os.path.join(SAIDA, "agrupamento_por_genoma.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["conjunto", "genoma", "especie", "genero", "subunidades_no_genoma",
                "subunidades_no_aglomerado", "genes_no_aglomerado", "contig",
                "gene_inicial", "gene_final", "span_em_genes", "operon_misto",
                "acima_do_limiar", "candidatas"])
    w.writerows(linhas)
with open(os.path.join(SAIDA, "resumo_por_conjunto.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["conjunto", "subunidades_procuradas", "subunidades_com_algum_acerto",
                "genomas_com_3+", "genomas_com_par_adjacente", "destes_mistos",
                "P_do_nulo", "generos_do_par"])
    w.writerows(resumo)
with open(os.path.join(SAIDA, "operons_exemplo.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["conjunto", "genoma", "genero", "contig", "gene", "ko", "situacao"])
    w.writerows(exemplos)

# --------------------------------------------------------------- nuo x hidrogenase-4
print("\n== distancia entre o complexo I e a hidrogenase-4")
dist_linhas, mesmos, dists = [], 0, []
for g in sorted(ESPECIE_DO_GENOMA):
    a1 = melhor_do_conjunto.get((PAR_NUO, g)); a2 = melhor_do_conjunto.get((PAR_HID, g))
    if not a1 or not a2 or not a1[0] or not a2[0]:
        continue
    if a1[0] != a2[0]:
        dist_linhas.append([g, GEN[ESPECIE_DO_GENOMA[g]], a1[0], a2[0], "", "contigs diferentes"])
        continue
    mesmos += 1
    d = 0 if not (a2[1] > a1[2] or a1[1] > a2[2]) else \
        (a2[1] - a1[2] - 1 if a2[1] > a1[2] else a1[1] - a2[2] - 1)
    dists.append(d)
    dist_linhas.append([g, GEN[ESPECIE_DO_GENOMA[g]], a1[0], a2[0], d,
                        "sobrepostos" if d == 0 else
                        "vizinhos" if d <= VIZINHO else "mesmo contig, separados"])
with open(os.path.join(SAIDA, "nuo_x_hidrogenase4.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["genoma", "genero", "contig_nuo", "contig_hid4", "genes_entre", "situacao"])
    w.writerows(dist_linhas)
difs = sum(1 for l in dist_linhas if l[5] == "contigs diferentes")
print("   genomas com os dois aglomerados: %d" % len(dist_linhas))
print("   contigs diferentes: %d | mesmo contig: %d" % (difs, mesmos))
if dists:
    dists.sort()
    viz = sum(1 for d in dists if d <= VIZINHO)
    print("   no mesmo contig: %d vizinhos (ate %d genes), %d separados"
          % (viz, VIZINHO, len(dists) - viz))
    print("   distancia em genes: minima %d, mediana %d, maxima %d"
          % (dists[0], dists[len(dists) // 2], dists[-1]))

# --------------------------------------------------------------- arquelo por genero
print("\n== genes do arquelo e do pilus, por genero")
GENEROS = sorted(set(GEN.values()))
esp_do_genero = defaultdict(list)
for s in ESPECIES:
    esp_do_genero[GEN[s]].append(s)
def estado_sp(ko, sp):
    gl = genomas[sp]
    ac = sum(1 for g in gl if (g, ko) in pos_acima)
    ca = sum(1 for g in gl if (g, ko) in pos_cand)
    if ac * 2 >= len(gl):
        return "sim"
    if (ac + ca) * 2 >= len(gl):
        return "duv"
    return "nao"
with open(os.path.join(SAIDA, "arquelo_por_genero.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["ko", "proteina"] + ["%s (%d sp)" % (g, len(esp_do_genero[g])) for g in GENEROS])
    print("   %-8s %-22s %s" % ("ko", "proteina",
                                " ".join("%-7s" % g[:7] for g in GENEROS)))
    for ko, nm in ARQUELO.items():
        cel = []
        for gg in GENEROS:
            c = Counter(estado_sp(ko, s) for s in esp_do_genero[gg])
            cel.append("%d/%d/%d" % (c["sim"], c["duv"], c["nao"]))
        w.writerow([ko, nm] + cel)
        print("   %-8s %-22s %s" % (ko, nm[:22], " ".join("%-7s" % x for x in cel)))

print("\n" + "=" * 78)
print("RESUMO (em %d genomas)" % len(ESPECIE_DO_GENOMA))
print("=" * 78)
print("%-44s %5s %6s %6s %8s" % ("conjunto", "sub.", "3+", "par", "P"))
for nome, nk, nsa, com3, com2, mistos, p, ger in resumo:
    print("%-44s %5d %6d %6d %8s" % (nome[:44], nsa, com3, com2, p or "-"))
    if ger and com2:
        print("      generos do par: %s" % ger)

alvo_zip = os.path.join(SAIDA, "sintenia_uba184.zip")
with zipfile.ZipFile(alvo_zip, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(SAIDA)):
        if f.endswith(".tsv"):
            z.write(os.path.join(SAIDA, f), f)
print("\narquivos em %s" % SAIDA)
print("pacote: %s" % alvo_zip)
print("\nTERMINOU")
