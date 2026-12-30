#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
desempate_perfil_uba184.py

Decide se cada acerto "em duvida" da re-busca e uma copia divergente do gene
procurado ou apenas homologia distante de outra familia.

O problema: a etapa 08 atribui UM KO por proteina, o de melhor pontuacao, e a
re-busca sem limiar nao faz essa arbitragem. Entao uma proteina cujo lugar
verdadeiro e outro KO aparece como "duvida" do KO procurado. Em superfamilias
- complexo I, oxidases heme-cobre, hidrogenases - isso infla a duvida.

O desempate, para cada proteina com acerto duvidoso:

  ja foi atribuida a OUTRO KO acima do limiar  ->  homologia distante, sai da conta
  nao foi atribuida a KO nenhum                ->  candidata a versao divergente

A segunda categoria e a unica que sustenta a afirmacao de "versao divergente",
e e a que merece arvore de gene depois, como foi feito com pstC e pstA.

Usa o .tbl que a re-busca ja deixou em 16_confere_perfil/.parcial/, entao roda
em segundos e nao chama o hmmsearch de novo.

COM --completo, faz tambem o passo caro: pega as proteinas candidatas (as sem
atribuicao) e as compara com o KOfam INTEIRO, para dizer contra qual perfil
cada uma pontua melhor. So assim se sabe que nenhum decimo KO, fora da nossa
lista, explica melhor a proteina. Leva de 10 a 40 minutos.

COMO RODAR
    python3 desempate_perfil_uba184.py
    python3 desempate_perfil_uba184.py --completo
    python3 desempate_perfil_uba184.py --kofam /caminho/do/kofam

SAIDAS em 17_desempate/
    duvidas_por_proteina.tsv    cada acerto duvidoso e seu veredito
    revisao_por_ko.tsv          a contagem por especie, antes e depois do desempate
    melhor_ko_das_candidatas.tsv  (so com --completo)
"""

import os, sys, csv, gzip, glob, zipfile, shutil, subprocess
from collections import defaultdict, Counter

JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
AMB_MINA = "acid mine / tailings"
RAZAO_SIM, RAZAO_DUV = 1.00, 0.50
COMPLETO = "--completo" in sys.argv
KOFAM_ARG = None
for i, a in enumerate(sys.argv):
    if a == "--kofam" and i + 1 < len(sys.argv):
        KOFAM_ARG = os.path.abspath(os.path.expanduser(sys.argv[i + 1]))

def achar_raiz():
    alvos = ("08_genomica", "16_confere_perfil")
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
    sys.exit("Nao achei a pasta UBA184 com 08_genomica e 16_confere_perfil dentro.\n"
             "Rode antes o confere_perfil_uba184.py.")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)
SAIDA = os.path.join(RAIZ, "17_desempate")
try:
    os.makedirs(SAIDA, exist_ok=True)
    open(os.path.join(SAIDA, ".t"), "w").write("ok"); os.remove(os.path.join(SAIDA, ".t"))
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "17_desempate")
    os.makedirs(SAIDA, exist_ok=True)
    print("   aviso: gravando fora do projeto")
print("saida:", SAIDA)

TBLS = sorted(glob.glob(os.path.join(RAIZ, "16_confere_perfil", ".parcial", "alvos*.tbl")))
if not TBLS:
    sys.exit("Nao achei o .tbl da re-busca em 16_confere_perfil/.parcial/.\n"
             "Rode antes o confere_perfil_uba184.py.")
TBL = TBLS[-1]
print("tabela da re-busca:", os.path.basename(TBL))

# --------------------------------------------------------------- KOfam
cands = [KOFAM_ARG] if KOFAM_ARG else []
for base in (os.path.expanduser("~/db/kofam"), os.path.expanduser("~/db"),
             os.path.expanduser("~"), os.path.dirname(RAIZ)):
    if base and os.path.isdir(base):
        for raiz, subdirs, arqs in os.walk(base):
            if raiz.count(os.sep) - base.rstrip(os.sep).count(os.sep) > 4:
                subdirs[:] = []; continue
            subdirs[:] = [s for s in subdirs if not s.startswith(".")]
            if "ko_list" in arqs:
                cands.append(raiz)
KOFAM, LIMIAR, DEF = None, {}, {}
for c in dict.fromkeys(x for x in cands if x):
    kl = os.path.join(c, "ko_list")
    if not os.path.exists(kl):
        continue
    lim, dfn = {}, {}
    with open(kl) as fh:
        rd = csv.reader(fh, delimiter="\t"); cab = next(rd)
        it = cab.index("threshold") if "threshold" in cab else 1
        for r in rd:
            if not r:
                continue
            dfn[r[0]] = r[-1]
            try:
                lim[r[0]] = float(r[it])
            except (ValueError, IndexError):
                pass
    if len(dfn) > len(DEF):
        KOFAM, LIMIAR, DEF = c, lim, dfn
if not KOFAM:
    sys.exit("Nao achei o KOfam. Passe --kofam /caminho/do/kofam.")
print("KOfam: %s (%d KOs, %d com limiar)" % (KOFAM, len(DEF), len(LIMIAR)))

# --------------------------------------------------------------- dados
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

# mapa: id unico <-> (genoma, proteina)
uid_para = defaultdict(list); prot_para_uid = {}
with open(os.path.join(RAIZ, "08_genomica", "protein_map.tsv")) as fh:
    for linha in fh:
        c = linha.rstrip("\n").split("\t")
        if len(c) < 3 or c[0].lower() in ("genome", "genoma"):
            continue
        uid_para[c[2]].append((c[0], c[1]))
        prot_para_uid[(c[0], c[1])] = c[2]
print("   mapa: %d ids unicos" % len(uid_para))

# atribuicao da etapa 08: (genoma, proteina) -> [(ko, razao)]
atrib = defaultdict(list); tem = defaultdict(set)
with gzip.open(os.path.join(RAIZ, "08_genomica", "ko_hits.tsv.gz"), "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            razao = float(r["ratio"])
        except (TypeError, ValueError):
            razao = 1.0
        atrib[(r["genome"], r["protein"])].append((r["ko"], razao))
        tem[r["ko"]].add(r["genome"])
print("   proteinas com KO atribuido pela etapa 08: %d" % len(atrib))

def presente_antes(ko, sp):
    gl = genomas[sp]
    return sum(1 for g in gl if g in tem[ko]) * 2 >= len(gl)

# --------------------------------------------------------------- desempate
print("\n== desempatando as duvidas")
# acertos duvidosos: 0,5 <= razao < 1
duvidas = defaultdict(list)       # ko -> [(genoma, proteina, razao)]
acertos_bons = defaultdict(set)   # ko -> genomas com razao >= 1
with open(TBL) as fh:
    for linha in fh:
        if linha.startswith("#"):
            continue
        c = linha.split()
        if len(c) < 6:
            continue
        alvo, ko, score = c[0], c[2].split(".")[0], float(c[5])
        lim = LIMIAR.get(ko, 0.0)
        if lim <= 0:
            continue
        razao = score / lim
        pares = uid_para.get(alvo) or []
        if not pares and alvo in prot_para_uid.values():
            pares = []
        for g, p in pares:
            if razao >= RAZAO_SIM:
                acertos_bons[ko].add(g)
            elif razao >= RAZAO_DUV:
                duvidas[ko].append((g, p, razao))

linhas_saida = []
cand_prot = {}            # (genoma, proteina) -> uid, das candidatas
for ko in sorted(duvidas):
    for g, p, razao in duvidas[ko]:
        outros = [(k, r) for k, r in atrib.get((g, p), []) if k != ko and r >= 1.0]
        mesmo = [(k, r) for k, r in atrib.get((g, p), []) if k == ko]
        if outros:
            outros.sort(key=lambda x: -x[1])
            vered = "homologia distante: atribuida a %s (razao %.2f)" % (outros[0][0], outros[0][1])
            cat = "outro_ko"
        elif mesmo:
            vered = "ja atribuida a este KO"
            cat = "mesmo_ko"
        else:
            vered = "candidata: nenhum KO passou do limiar nesta proteina"
            cat = "candidata"
            cand_prot[(g, p)] = prot_para_uid.get((g, p), "")
        linhas_saida.append([ko, DEF.get(ko, ""), g, p, "%.3f" % razao, cat, vered])

with open(os.path.join(SAIDA, "duvidas_por_proteina.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["ko", "definicao", "genoma", "proteina", "razao", "categoria", "veredito"])
    w.writerows(linhas_saida)

cont = Counter(l[5] for l in linhas_saida)
print("   acertos duvidosos: %d" % len(linhas_saida))
for k in ("candidata", "outro_ko", "mesmo_ko"):
    print("     %-12s %d" % (k, cont.get(k, 0)))

# --------------------------------------------------------------- revisao por KO
duv_cand = defaultdict(set)      # ko -> genomas com duvida que SOBREVIVE
for ko, _, g, p, _, cat, _ in linhas_saida:
    if cat == "candidata":
        duv_cand[ko].add(g)

def estado_revisto(ko, sp):
    gl = genomas[sp]
    sim = sum(1 for g in gl if g in acertos_bons[ko])
    duv = sum(1 for g in gl if g not in acertos_bons[ko] and g in duv_cand[ko])
    nao = len(gl) - sim - duv
    m = max(sim, duv, nao)
    if sim == m and sim > duv and sim > nao:
        return "sim"
    if nao == m and nao > sim and nao > duv:
        return "nao"
    return "duv"

with open(os.path.join(SAIDA, "revisao_por_ko.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["ko", "definicao", "especies_etapa08",
                "duvidas_brutas", "duvidas_candidatas",
                "mina_sim/duv/nao", "outras_sim/duv/nao", "veredito_revisto"])
    todos_ko = sorted(set(duvidas) | set(acertos_bons))
    print("\n   " + "-" * 70)
    print("   DEPOIS DO DESEMPATE")
    print("   " + "-" * 70)
    for ko in todos_ko:
        brutas = len({g for g, _, _ in duvidas.get(ko, [])})
        cands_n = len(duv_cand.get(ko, ()))
        mi = Counter(estado_revisto(ko, s) for s in ESPECIES if AMB.get(s) == AMB_MINA)
        ou = Counter(estado_revisto(ko, s) for s in ESPECIES if AMB.get(s) != AMB_MINA)
        sim, duv = mi["sim"] + ou["sim"], mi["duv"] + ou["duv"]
        v = ("ausente" if sim == 0 and duv == 0 else
             "so candidatas divergentes" if sim == 0 else "presente")
        antes = sum(1 for s in ESPECIES if presente_antes(ko, s))
        w.writerow([ko, DEF.get(ko, ""), antes, brutas, cands_n,
                    "%d/%d/%d" % (mi["sim"], mi["duv"], mi["nao"]),
                    "%d/%d/%d" % (ou["sim"], ou["duv"], ou["nao"]), v])
        if brutas or sim:
            print("     %-8s etapa08 %2d | duvidas %3d -> %3d candidatas | mina %2d/%2d/%2d"
                  " | outras %2d/%2d/%2d  %s"
                  % (ko, antes, brutas, cands_n, mi["sim"], mi["duv"], mi["nao"],
                     ou["sim"], ou["duv"], ou["nao"], (DEF.get(ko) or "")[:26]))

# --------------------------------------------------------------- passo caro
if COMPLETO and cand_prot:
    print("\n== --completo: comparando as candidatas com o KOfam inteiro")
    faa = os.path.join(RAIZ, "08_genomica", "unique.faa")
    hmmsearch = shutil.which("hmmsearch")
    if not hmmsearch or not os.path.exists(faa):
        print("   nao da: falta o hmmsearch ou o unique.faa")
    else:
        uids = {u for u in cand_prot.values() if u}
        sub = os.path.join(SAIDA, ".candidatas.faa")
        escrevendo, n = False, 0
        with open(faa) as fh, open(sub, "w") as out:
            for linha in fh:
                if linha.startswith(">"):
                    nome = linha[1:].split()[0]
                    escrevendo = nome in uids
                    n += 1 if escrevendo else 0
                if escrevendo:
                    out.write(linha)
        print("   proteinas candidatas extraidas: %d" % n)
        todos = os.path.join(SAIDA, ".kofam_todos.hmm")
        if not os.path.exists(todos):
            print("   reunindo os perfis do KOfam (demora alguns minutos) ...", flush=True)
            with open(todos, "w") as out:
                for p in sorted(glob.glob(os.path.join(KOFAM, "profiles", "K*.hmm"))):
                    out.write(open(p).read())
        tb = os.path.join(SAIDA, ".candidatas.tbl")
        if not os.path.exists(tb):
            print("   rodando o hmmsearch contra o KOfam inteiro ...", flush=True)
            subprocess.run([hmmsearch, "--cpu", str(max(1, (os.cpu_count() or 2) - 1)),
                            "-T", "5", "--domT", "5", "--tblout", tb, "-o", os.devnull,
                            todos, sub], check=True)
        melhor = {}
        with open(tb) as fh:
            for linha in fh:
                if linha.startswith("#"):
                    continue
                c = linha.split()
                if len(c) < 6:
                    continue
                u, ko, sc = c[0], c[2].split(".")[0], float(c[5])
                lim = LIMIAR.get(ko, 0.0)
                r = sc / lim if lim > 0 else 0.0
                if u not in melhor or r > melhor[u][1]:
                    melhor[u] = (ko, r)
        with open(os.path.join(SAIDA, "melhor_ko_das_candidatas.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["ko_procurado", "genoma", "proteina", "melhor_ko_no_kofam",
                        "razao", "definicao_do_melhor", "veredito"])
            for ko, _, g, p, razao, cat, _ in linhas_saida:
                if cat != "candidata":
                    continue
                u = cand_prot.get((g, p), "")
                bk, br = melhor.get(u, ("", 0.0))
                v = ("o melhor perfil e o proprio: candidata forte" if bk == ko else
                     "o melhor perfil e %s: a duvida nao sustenta %s" % (bk, ko) if bk else
                     "nenhum perfil passou de 5 bits")
                w.writerow([ko, g, p, bk, "%.3f" % br, DEF.get(bk, ""), v])
        fortes = Counter()
        for ko, _, g, p, _, cat, _ in linhas_saida:
            if cat == "candidata" and melhor.get(cand_prot.get((g, p), ""), ("", 0))[0] == ko:
                fortes[ko] += 1
        print("\n   candidatas cujo melhor perfil em todo o KOfam e o proprio KO:")
        if fortes:
            for ko, n in fortes.most_common():
                print("     %-8s %3d proteinas  %s" % (ko, n, (DEF.get(ko) or "")[:40]))
        else:
            print("     nenhuma: toda duvida se explica melhor por outro perfil")
elif COMPLETO:
    print("\n== --completo: nao ha candidata para comparar")
else:
    print("\n   Para fechar a questao, rode de novo com --completo: ele compara as")
    print("   candidatas com os %d perfis do KOfam e diz se o melhor e o proprio KO." % len(DEF))

alvo_zip = os.path.join(SAIDA, "desempate_perfil_uba184.zip")
with zipfile.ZipFile(alvo_zip, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(SAIDA)):
        if f.endswith(".tsv"):
            z.write(os.path.join(SAIDA, f), f)
print("\narquivos em %s" % SAIDA)
print("pacote: %s" % alvo_zip)
print("\nTERMINOU")
