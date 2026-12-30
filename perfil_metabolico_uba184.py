#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
perfil_metabolico_uba184.py

Levanta o perfil metabolico e de locomocao dos Lutacidiplasmatales a partir da
tabela de KOs que a etapa 08 ja gerou. Nao ha calculo novo nem simulacao: e
consulta, e roda em segundos.

Responde: o que respiram, como obtem carbono e energia, se tem arquelo e
quimiotaxia, e quais marcadores-chave estao ausentes e merecem re-busca sem
limiar.

Duas salvaguardas, porque esta analise vive de identificadores de KO:

1. Cada sistema e levantado de DUAS formas - por uma lista de KOs escolhida a
   mao e por busca de palavra-chave nas definicoes do KOfam. A segunda pega o
   que a primeira perdeu por engano de identificador.
2. Todo KO da lista a mao que nao exista no conjunto do KOfam e denunciado em
   KOS_INEXISTENTES, para voce nao tomar um erro de digitacao por ausencia
   biologica.

A tabela de KOs so guarda acertos ACIMA do limiar do KOfam. Como as permeases
do Pst mostraram, uma ausencia ai pode ser uma copia divergente. Por isso o
script escreve tambem a lista dos marcadores ausentes, pronta para a re-busca
sem limiar.

ENTRADAS (procuradas dentro da pasta UBA184)
    08_genomica/ko_hits.tsv.gz
    08_genomica/genome_features.tsv
    08_genomica/ko_names.tsv
    10_arvore_final/final_tips.tsv

SAIDAS em 15_perfil/
    ko_por_especie.tsv          presenca de cada KO relevante em cada especie
    sistemas_por_genero.tsv     cada sistema, gene a gene, por genero
    vias_completude.tsv         quantos passos de cada via estao presentes
    ausencias_a_conferir.tsv    marcadores ausentes, para re-busca sem limiar
    perfil_metabolico_uba184.zip

COMO RODAR
    python3 perfil_metabolico_uba184.py
"""

import os, sys, csv, gzip, zipfile, re
from collections import defaultdict, Counter

try:
    import numpy as np  # noqa: F401  (so para avisar cedo se faltar)
except ImportError:
    pass  # este script nao precisa de numpy

JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
AMB_MINA = "acid mine / tailings"
MIN_FRACAO = 0.5   # presente na especie se pelo menos metade dos genomas tem

# --------------------------------------------------------------- sistemas
# Cada sistema: lista de KOs escolhidos a mao + palavras-chave para varrer as
# definicoes do KOfam. As palavras-chave cobrem o que a lista possa ter errado.
SISTEMAS = [
 ("Cadeia respiratoria: complexo I (NADH desidrogenase)",
  ["K00330","K00331","K00332","K00333","K00334","K00335","K00336","K00337",
   "K00338","K00339","K00340","K00341","K00342","K00343"],
  ["NADH-quinone oxidoreductase","NADH dehydrogenase"]),
 ("Cadeia respiratoria: succinato desidrogenase / fumarato redutase",
  ["K00239","K00240","K00241","K00242","K00244","K00245","K00246","K00247"],
  ["succinate dehydrogenase","fumarate reductase"]),
 ("Cadeia respiratoria: citocromo c oxidase aa3",
  ["K02274","K02275","K02276","K02277"],
  ["cytochrome c oxidase"]),
 ("Cadeia respiratoria: citocromo bd",
  ["K00425","K00426","K22501"],
  ["cytochrome bd","cytochrome d ubiquinol"]),
 ("Cadeia respiratoria: citocromo bc1 / b6f",
  ["K00411","K00412","K00413"],
  ["ubiquinol-cytochrome c reductase","cytochrome b6"]),
 ("ATP sintase de arqueia (tipo A/V)",
  ["K02117","K02118","K02119","K02120","K02121","K02122","K02123","K02124"],
  ["V/A-type H+-transporting ATPase","V-type H+-transporting ATPase"]),
 ("ATP sintase tipo F",
  ["K02111","K02112","K02113","K02114","K02115"],
  ["F-type H+-transporting ATPase"]),
 ("Aceptores alternativos: nitrogenio",
  ["K00370","K00371","K00374","K02567","K02568","K00368","K15864","K04561",
   "K00376","K00362","K00363","K03385"],
  ["nitrate reductase","nitrite reductase","nitric oxide reductase",
   "nitrous oxide reductase"]),
 ("Aceptores alternativos: DMSO, TMAO e polissulfeto",
  ["K07306","K07307","K07308","K07811","K07812","K08351","K08352","K08353"],
  ["dimethyl sulfoxide reductase","trimethylamine-N-oxide reductase",
   "thiosulfate reductase","polysulfide reductase"]),
 ("Enxofre: oxidacao",
  ["K17218","K17222","K17223","K17224","K17225","K17226","K17227","K16952",
   "K28385","K28386","K28387"],
  ["sulfide:quinone","sulfur oxygenase","thiosulfate","sulfur dioxygenase",
   "heterodisulfide reductase"]),
 ("Enxofre: reducao dissimilatoria e ativacao do sulfato",
  ["K11180","K11181","K00394","K00395","K00958","K00860","K00955","K00957"],
  ["sulfite reductase","adenylylsulfate","sulfate adenylyltransferase"]),
 ("Hidrogenio",
  ["K06281","K06282","K00436","K18005","K18006","K18007",
   "K12136","K12137","K12138","K12139","K12140","K12141","K12142","K12143"],
  ["hydrogenase"]),
 ("Ferro e cobre",
  ["K00522","K02016","K07243","K03327","K14166","K20534"],
  ["ferritin","ferrous iron","iron(III) transport","sulfocyanin",
   "multicopper oxidase","rusticyanin"]),
 ("Estresse oxidativo",
  ["K04565","K04564","K03782","K03781","K00432","K05919","K04077"],
  ["superoxide dismutase","catalase","peroxiredoxin","rubrerythrin",
   "glutathione peroxidase"]),
 ("Glicolise (EMP) e via de Entner-Doudoroff",
  ["K00844","K01810","K00850","K01623","K01624","K00134","K00927","K01803",
   "K01689","K00873","K01625","K17463","K00036","K01057","K07404"],
  ["glucose-6-phosphate isomerase","phosphofructokinase",
   "fructose-bisphosphate aldolase","pyruvate kinase",
   "2-dehydro-3-deoxyphosphogluconate aldolase","gluconate dehydratase"]),
 ("Ciclo do acido citrico",
  ["K01647","K01681","K01682","K00031","K00164","K00658","K00382","K01902",
   "K01903","K00234","K00235","K01676","K01679","K00024","K00025"],
  ["citrate synthase","aconitate hydratase","isocitrate dehydrogenase",
   "2-oxoglutarate dehydrogenase","succinyl-CoA","fumarate hydratase",
   "malate dehydrogenase"]),
 ("Fixacao de carbono",
  ["K01601","K01602","K00855","K01006","K01007","K15230","K15231",
   "K14468","K14469","K15016","K00169","K00170","K00171","K00172"],
  ["ribulose-bisphosphate carboxylase","ATP citrate",
   "acetyl-CoA decarbonylase","4-hydroxybutyryl-CoA",
   "pyruvate ferredoxin oxidoreductase"]),
 ("Heterotrofia: peptidases e transporte de peptideos e aminoacidos",
  [],
  ["oligopeptide transport system","dipeptide transport system",
   "peptidase","aminopeptidase","branched-chain amino acid transport"]),
 ("Heterotrofia: glicosidases e acucares",
  [],
  ["glycoside hydrolase","alpha-amylase","beta-glucosidase",
   "simple sugar transport system","monosaccharide-transporting"]),
 ("Locomocao: arquelo e flagelo",
  ["K07325","K07326","K07327","K07328","K07329","K07330","K07331","K07332",
   "K02406","K02556","K02557","K02400"],
  ["archaell","flagell"]),
 ("Locomocao: quimiotaxia",
  ["K03406","K03407","K03408","K03409","K03410","K03411","K03412","K03413",
   "K03414","K03415","K02660"],
  ["chemotaxis","methyl-accepting"]),
 ("Pili e adesao",
  ["K02652","K02653","K02654","K02662","K02669"],
  ["pilus assembly","type IV pili","prepilin"]),
 ("Metais: resistencia e transporte",
  ["K03325","K01551","K00520","K03893","K07798","K01533","K17686","K07240",
   "K03327","K03699"],
  ["arsenite","arsenate","mercuric","cadmium","copper-exporting",
   "cobalt-zinc-cadmium","zinc/cadmium"]),
 ("Fosfato",
  ["K02036","K02037","K02038","K02039","K02040","K08176","K02041","K07657"],
  ["phosphate transport system","phosphate:Na+ symporter",
   "inorganic phosphate transporter"]),
 ("Via do heme",
  ["K02492","K01698","K01749","K01719","K01599","K01772","K00228","K00231"],
  ["porphobilinogen","uroporphyrinogen","coproporphyrinogen",
   "protoporphyrin","ferrochelatase","glutamyl-tRNA reductase"]),
]

# vias cuja completude vale reportar (lista a mao, passo a passo)
VIAS = {
 "Glicolise (EMP), passos nucleares": ["K00844","K01810","K00850","K01623",
     "K00134","K00927","K01803","K01689","K00873"],
 "Ciclo do acido citrico, passos nucleares": ["K01647","K01681","K00031",
     "K00164","K01902","K00234","K01679","K00024"],
 "Via do heme": ["K02492","K01698","K01749","K01719","K01599","K01772"],
 "Arquelo, nucleo motor": ["K07325","K07326","K07327","K07328","K07329"],
 "Quimiotaxia, nucleo": ["K03407","K03408","K03410","K03412","K03413"],
}

# --------------------------------------------------------------- achar a pasta
def achar_raiz():
    alvos = ("08_genomica", "10_arvore_final")
    cands = []
    d = os.path.abspath(os.getcwd())
    while True:
        cands += [d, os.path.join(d, "UBA184")]
        pai = os.path.dirname(d)
        if pai == d:
            break
        d = pai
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
    vistos = set()
    for c in cands:
        c = os.path.abspath(c)
        if c in vistos:
            continue
        vistos.add(c)
        if all(os.path.isdir(os.path.join(c, a)) for a in alvos):
            return c
    sys.exit("Nao achei a pasta UBA184 (com 08_genomica e 10_arvore_final dentro).")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)

def escolher_saida():
    for base, fora in ((RAIZ, False), (os.path.abspath(os.getcwd()), True)):
        alvo = os.path.join(base, "15_perfil")
        try:
            os.makedirs(alvo, exist_ok=True)
            t = os.path.join(alvo, ".teste_escrita")
            with open(t, "w") as fh:
                fh.write("ok")
            os.remove(t)
            if fora:
                print("   aviso: gravando fora do projeto, que nao aceita escrita")
            return alvo
        except OSError as e:
            print("   nao da para gravar em %s (%s)" % (alvo, e.strerror or e))
    sys.exit("Nao consegui gravar em lugar nenhum. Rode de uma pasta sua, como ~/Downloads.")

SAIDA = escolher_saida()
print("saida:", SAIDA)

def caminho(*p):
    f = os.path.join(RAIZ, *p)
    if not os.path.exists(f):
        sys.exit("Falta o arquivo: %s" % f)
    return f

# --------------------------------------------------------------- ler
print("\n== lendo as entradas")
with open(caminho("10_arvore_final", "final_tips.tsv")) as fh:
    tips = [r for r in csv.DictReader(fh, delimiter="\t") if r["gtdb_species"] != "outgroup"]
GENERO_DA_ESPECIE = {r["gtdb_species"]: r["gtdb_genus"] for r in tips}
AMBIENTE = {r["gtdb_species"]: r["main_environment"] for r in tips}
print("   especies:", len(GENERO_DA_ESPECIE))

with open(caminho("08_genomica", "genome_features.tsv")) as fh:
    gfeat = list(csv.DictReader(fh, delimiter="\t"))
genomas = defaultdict(list)
for r in gfeat:
    genomas[r["species"]].append(r["genome"])
# junta as duas especies de Gimliplasma, como no resto do trabalho
a, b = JUNTAR
if b in genomas:
    genomas[a] = sorted(set(genomas[a]) | set(genomas.pop(b)))
    GENERO_DA_ESPECIE.pop(b, None)
    AMBIENTE.pop(b, None)
ESPECIES = [s for s in GENERO_DA_ESPECIE if s in genomas]
print("   genomas: %d | especies apos a juncao: %d" % (len(gfeat), len(ESPECIES)))

with open(caminho("08_genomica", "ko_names.tsv")) as fh:
    linhas = list(csv.reader(fh, delimiter="\t"))
ic = {c: i for i, c in enumerate(linhas[0])}
DEF_KO = {r[ic["ko"]]: r[ic["definition"]] for r in linhas[1:] if r}

tem = defaultdict(set)     # ko -> genomas
with gzip.open(caminho("08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        tem[r["ko"]].add(r["genome"])
print("   KOs com acerto acima do limiar:", len(tem))
print("   KOs definidos no KOfam:", len(DEF_KO))

# --------------------------------------------------------------- montar
def presente(ko, sp):
    gl = genomas[sp]
    return sum(1 for g in gl if g in tem[ko]) >= MIN_MET(len(gl))
def MIN_MET(n):
    return (n + 1) // 2 if n % 2 else n // 2

por_palavra = {}
for nome, kos, palavras in SISTEMAS:
    achados = set(kos)
    for p in palavras:
        rp = re.compile(re.escape(p), re.I)
        achados |= {k for k, d in DEF_KO.items() if rp.search(d)}
    por_palavra[nome] = achados

KOS_INEXISTENTES = sorted({k for _, kos, _ in SISTEMAS for k in kos if k not in DEF_KO})
TODOS = sorted(set().union(*por_palavra.values()))
print("   KOs relevantes reunidos: %d" % len(TODOS))
if KOS_INEXISTENTES:
    print("   ATENCAO: %d KOs da lista a mao nao existem no KOfam: %s"
          % (len(KOS_INEXISTENTES), ", ".join(KOS_INEXISTENTES)))

GENEROS = sorted(set(GENERO_DA_ESPECIE.values()))
esp_do_genero = defaultdict(list)
for s in ESPECIES:
    esp_do_genero[GENERO_DA_ESPECIE[s]].append(s)

pres = {ko: {s: presente(ko, s) for s in ESPECIES} for ko in TODOS}

# 1) KO por especie
with open(os.path.join(SAIDA, "ko_por_especie.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["ko", "definicao"] + ESPECIES)
    for ko in TODOS:
        w.writerow([ko, DEF_KO.get(ko, "")] + [int(pres[ko][s]) for s in ESPECIES])

# 2) sistemas por genero
with open(os.path.join(SAIDA, "sistemas_por_genero.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["sistema", "ko", "definicao"]
               + ["%s (%d sp)" % (g, len(esp_do_genero[g])) for g in GENEROS])
    for nome, _, _ in SISTEMAS:
        for ko in sorted(por_palavra[nome]):
            if not any(pres[ko].values()):
                continue
            w.writerow([nome, ko, DEF_KO.get(ko, "")]
                       + ["%d/%d" % (sum(1 for s in esp_do_genero[g] if pres[ko][s]),
                                     len(esp_do_genero[g])) for g in GENEROS])

# 3) completude das vias
with open(os.path.join(SAIDA, "vias_completude.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["via", "passos"] + GENEROS)
    for via, kos in VIAS.items():
        kos = [k for k in kos if k in DEF_KO]
        linha = [via, len(kos)]
        for g in GENEROS:
            vals = [sum(1 for k in kos if pres.get(k, {}).get(s)) for s in esp_do_genero[g]]
            linha.append("%.1f" % (sum(vals) / len(vals)) if vals else "")
        w.writerow(linha)

# 4) ausencias a conferir sem limiar
chave = set()
for via, kos in VIAS.items():
    chave |= set(kos)
for nome in ("Locomocao: arquelo e flagelo", "Locomocao: quimiotaxia",
             "Cadeia respiratoria: citocromo c oxidase aa3",
             "Cadeia respiratoria: citocromo bd", "Enxofre: oxidacao",
             "Enxofre: reducao dissimilatoria e ativacao do sulfato", "Hidrogenio"):
    chave |= {k for k in por_palavra[nome] if k in DEF_KO}
with open(os.path.join(SAIDA, "ausencias_a_conferir.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["ko", "definicao", "especies_com_o_gene", "motivo"])
    for ko in sorted(chave):
        n = sum(1 for s in ESPECIES if pres.get(ko, {}).get(s))
        if n == 0:
            w.writerow([ko, DEF_KO.get(ko, ""), 0, "ausente em todas acima do limiar"])
        elif n <= 3:
            w.writerow([ko, DEF_KO.get(ko, ""), n, "quase ausente; conferir se ha copia divergente"])

# --------------------------------------------------------------- zip e resumo
alvo = os.path.join(SAIDA, "perfil_metabolico_uba184.zip")
with zipfile.ZipFile(alvo, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(SAIDA)):
        if f.endswith(".tsv"):
            z.write(os.path.join(SAIDA, f), f)

print("\n" + "=" * 68)
print("RESUMO")
print("=" * 68)
for nome, _, _ in SISTEMAS:
    kos = [k for k in sorted(por_palavra[nome]) if any(pres[k].values())]
    if not kos:
        print("\n%s\n   NENHUM gene presente em nenhuma especie" % nome)
        continue
    print("\n%s  (%d de %d KOs presentes em alguma especie)"
          % (nome, len(kos), len(por_palavra[nome])))
    universal = [k for k in kos if all(pres[k].values())]
    print("   em todas as %d especies: %s" % (len(ESPECIES), len(universal)))
    for k in kos[:14]:
        n = sum(1 for s in ESPECIES if pres[k][s])
        nm = sum(1 for s in ESPECIES if pres[k][s] and AMBIENTE.get(s) == AMB_MINA)
        print("     %-8s %3d/%d especies (%2d de mina)  %s"
              % (k, n, len(ESPECIES), nm, DEF_KO.get(k, "")[:46]))
    if len(kos) > 14:
        print("     ... mais %d na tabela" % (len(kos) - 14))

print("\n" + "-" * 68)
print("COMPLETUDE DAS VIAS (media de passos presentes por especie, por genero)")
print("-" * 68)
print("   %-42s %s" % ("via (passos)", "  ".join("%-7s" % g[:7] for g in GENEROS)))
for via, kos in VIAS.items():
    kos = [k for k in kos if k in DEF_KO]
    vals = []
    for g in GENEROS:
        v = [sum(1 for k in kos if pres.get(k, {}).get(s)) for s in esp_do_genero[g]]
        vals.append("%.1f" % (sum(v) / len(v)) if v else "-")
    print("   %-42s %s" % ("%s (%d)" % (via[:36], len(kos)),
                           "  ".join("%-7s" % x for x in vals)))

if KOS_INEXISTENTES:
    print("\nKOs da lista a mao que nao existem no KOfam (erro de identificador, nao ausencia):")
    print("   " + ", ".join(KOS_INEXISTENTES))
print("\narquivos em %s" % SAIDA)
print("pacote: %s" % alvo)
print("\nTERMINOU")
