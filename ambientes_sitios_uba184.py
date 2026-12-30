#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ambientes_sitios_uba184.py

Duas coisas que faltam para o eixo ambiental do artigo:

1. TABELA CRUZADA de genero por habitat, em especies e em genomas. Consulta
   local, segundos, e precisa estar no suplemento de qualquer jeito.

2. QUIMICA DOS SITIOS a partir dos metadados do BioSample no NCBI, com
   temperatura, pH, salinidade, condutividade e profundidade quando houver.
   Temos pH medido para as minas, vindo do artigo do Zheng, e NADA medido para
   as fontes termais - o que e um buraco se o artigo for usar "extremo" como
   eixo.

A etapa 2 usa a rede. Ela e a ultima, guarda o que baixa em 21_ambientes/.cache/
e, se falhar, o script diz o que falhou e entrega a etapa 1 assim mesmo.

ENTRADAS
    08_genomica/genome_features.tsv
    10_arvore_final/final_tips.tsv

SAIDAS em 21_ambientes/
    colunas_disponiveis.txt     o que genome_features.tsv ja traz, campo a campo
    genero_por_habitat.tsv      a tabela cruzada
    sitios_biosample.tsv        um registro por genoma, com o que o NCBI der
    resumo_por_habitat.tsv      temperatura e pH por grupo de habitat
    ambientes_sitios_uba184.zip

COMO RODAR
    python3 ambientes_sitios_uba184.py             tudo
    python3 ambientes_sitios_uba184.py --sem-rede  so a etapa 1
    python3 ambientes_sitios_uba184.py --email voce@dominio   (o NCBI pede
        um endereco para contato em uso automatizado; sem ele o script
        continua, mas o NCBI pode limitar mais cedo)
"""

import os, sys, csv, json, time, re, zipfile
from collections import defaultdict, Counter

SEM_REDE = "--sem-rede" in sys.argv
EMAIL = None
for i, a in enumerate(sys.argv):
    if a == "--email" and i + 1 < len(sys.argv):
        EMAIL = sys.argv[i + 1]

JUNTAR = ("s__JAJYEA01 sp021796385", "s__JAJYEA01 sp021832495")
ATRIBUTOS = ["temperature", "temp", "ph", "salinity", "conductivity", "depth",
             "elevation", "env_broad_scale", "env_local_scale", "env_medium",
             "isolation_source", "geo_loc_name", "collection_date", "altitude",
             "samp_collect_device", "diss_oxygen", "redox_potential"]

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
        if os.path.isdir(os.path.join(c, "08_genomica")):
            return c
    sys.exit("Nao achei a pasta UBA184 com 08_genomica dentro.")

RAIZ = achar_raiz()
print("pasta do projeto:", RAIZ)
SAIDA = os.path.join(RAIZ, "21_ambientes")
try:
    os.makedirs(os.path.join(SAIDA, ".cache"), exist_ok=True)
    t = os.path.join(SAIDA, ".t"); open(t, "w").write("ok"); os.remove(t)
except OSError:
    SAIDA = os.path.join(os.path.abspath(os.getcwd()), "21_ambientes")
    os.makedirs(os.path.join(SAIDA, ".cache"), exist_ok=True)
    print("   aviso: gravando fora do projeto")
CACHE = os.path.join(SAIDA, ".cache")
print("saida:", SAIDA)

def arq(*p):
    f = os.path.join(RAIZ, *p)
    if not os.path.exists(f):
        sys.exit("Falta o arquivo: %s" % f)
    return f

# --------------------------------------------------------------- 1) local
print("\n== 1) o que os metadados locais ja trazem")
with open(arq("10_arvore_final", "final_tips.tsv")) as fh:
    tips = [r for r in csv.DictReader(fh, delimiter="\t") if r["gtdb_species"] != "outgroup"]
GEN = {r["gtdb_species"]: r["gtdb_genus"] for r in tips}
AMB = {r["gtdb_species"]: r["main_environment"] for r in tips}
with open(arq("08_genomica", "genome_features.tsv")) as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    COLUNAS = list(rd.fieldnames)
    gfeat = list(rd)
genomas = defaultdict(list)
for r in gfeat:
    genomas[r["species"]].append(r)
a, b = JUNTAR
if b in genomas:
    genomas[a] = genomas[a] + genomas.pop(b)
    GEN.pop(b, None); AMB.pop(b, None)
ESPECIES = [s for s in GEN if s in genomas]
print("   especies: %d | genomas: %d | colunas: %d" % (len(ESPECIES), len(gfeat), len(COLUNAS)))

TERMAIS = [s for s in ESPECIES if AMB[s] == "hot spring / geothermal"]
with open(os.path.join(SAIDA, "colunas_disponiveis.txt"), "w") as fh:
    fh.write("colunas de genome_features.tsv\n")
    for c in COLUNAS:
        preenchidas = sum(1 for r in gfeat if (r.get(c) or "").strip() not in ("", "none", "NA"))
        fh.write("  %-26s %3d%% preenchida\n" % (c, round(100 * preenchidas / len(gfeat))))
    fh.write("\nos genomas de fonte termal, campo a campo\n")
    for s in TERMAIS:
        for r in genomas[s]:
            fh.write("\n  %s  (%s)\n" % (r["genome"], s))
            for c in COLUNAS:
                v = (r.get(c) or "").strip()
                if v and v not in ("none", "NA"):
                    fh.write("    %-24s %s\n" % (c, v[:90]))
print("   campos dos genomas termais escritos em colunas_disponiveis.txt")
achou_temp = [c for c in COLUNAS if re.search(r"temp", c, re.I)]
print("   coluna com temperatura em genome_features.tsv: %s"
      % (", ".join(achou_temp) if achou_temp else "NENHUMA"))

# --------------------------------------------------------------- tabela cruzada
HAB = sorted({AMB[s] for s in ESPECIES})
GENEROS = sorted({GEN[s] for s in ESPECIES})
with open(os.path.join(SAIDA, "genero_por_habitat.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["genero", "especies", "genomas"] + HAB + ["%s (genomas)" % h for h in HAB])
    for g in GENEROS:
        sps = [s for s in ESPECIES if GEN[s] == g]
        ce = Counter(AMB[s] for s in sps)
        cg = Counter(AMB[s] for s in sps for _ in genomas[s])
        w.writerow([g, len(sps), sum(len(genomas[s]) for s in sps)]
                   + [ce.get(h, 0) for h in HAB] + [cg.get(h, 0) for h in HAB])
    ce = Counter(AMB[s] for s in ESPECIES)
    cg = Counter(AMB[s] for s in ESPECIES for _ in genomas[s])
    w.writerow(["TOTAL", len(ESPECIES), sum(len(genomas[s]) for s in ESPECIES)]
               + [ce.get(h, 0) for h in HAB] + [cg.get(h, 0) for h in HAB])
print("\n   %-16s %4s %s" % ("genero", "sp", "  ".join("%-10s" % h[:10] for h in HAB)))
for g in GENEROS:
    sps = [s for s in ESPECIES if GEN[s] == g]
    ce = Counter(AMB[s] for s in sps)
    print("   %-16s %4d %s" % (g, len(sps),
                               "  ".join("%-10d" % ce.get(h, 0) for h in HAB)))
print("   %-16s %4d %s" % ("TOTAL", len(ESPECIES),
                           "  ".join("%-10d" % ce2 for ce2 in
                                     [Counter(AMB[s] for s in ESPECIES).get(h, 0) for h in HAB])))

# --------------------------------------------------------------- 2) rede
if SEM_REDE:
    print("\n== 2) pulada por --sem-rede")
else:
    print("\n== 2) metadados de BioSample no NCBI")
    import urllib.parse, urllib.request, urllib.error
    EUT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    def pega(prog, **kw):
        kw.setdefault("tool", "uba184_ambientes")
        if EMAIL:
            kw.setdefault("email", EMAIL)
        url = EUT + prog + "?" + urllib.parse.urlencode(kw)
        chave = re.sub(r"[^A-Za-z0-9]+", "_", url)[-120:]
        cam = os.path.join(CACHE, chave)
        if os.path.exists(cam):
            return open(cam, encoding="utf8", errors="replace").read()
        time.sleep(0.4)
        with urllib.request.urlopen(url, timeout=60) as r:
            txt = r.read().decode("utf8", "replace")
        open(cam, "w", encoding="utf8").write(txt)
        return txt

    acessos = [r["genome"] for r in gfeat]
    print("   genomas a consultar: %d" % len(acessos))
    bios, erro = {}, None
    try:
        for i in range(0, len(acessos), 40):
            lote = acessos[i:i + 40]
            termo = " OR ".join('%s[Assembly Accession]' % x for x in lote)
            js = json.loads(pega("esearch.fcgi", db="assembly", term=termo,
                                 retmax=200, retmode="json"))
            uids = js.get("esearchresult", {}).get("idlist", [])
            if not uids:
                continue
            res = json.loads(pega("esummary.fcgi", db="assembly",
                                  id=",".join(uids), retmode="json"))
            for u in uids:
                d = res.get("result", {}).get(u, {})
                acc = d.get("assemblyaccession", "")
                sam = d.get("biosampleaccn", "")
                if acc and sam:
                    bios[acc] = sam
            print("      %d de %d acessos resolvidos" % (len(bios), len(acessos)), flush=True)
    except Exception as e:
        erro = "ao resolver os BioSample: %s" % e
    atributos = {}
    if bios and not erro:
        sams = sorted(set(bios.values()))
        try:
            for i in range(0, len(sams), 50):
                lote = sams[i:i + 50]
                js = json.loads(pega("esearch.fcgi", db="biosample",
                                     term=" OR ".join(lote), retmax=200, retmode="json"))
                uids = js.get("esearchresult", {}).get("idlist", [])
                if not uids:
                    continue
                xml = pega("efetch.fcgi", db="biosample", id=",".join(uids),
                           rettype="full", retmode="xml")
                for bloco in re.split(r"<BioSample ", xml)[1:]:
                    m = re.search(r'accession="(SAM[^"]+)"', bloco)
                    if not m:
                        continue
                    d = {}
                    for am in re.finditer(
                            r'<Attribute[^>]*harmonized_name="([^"]+)"[^>]*>(.*?)</Attribute>',
                            bloco, re.S):
                        d[am.group(1).lower()] = re.sub(r"\s+", " ", am.group(2)).strip()
                    for am in re.finditer(
                            r'<Attribute[^>]*attribute_name="([^"]+)"[^>]*>(.*?)</Attribute>',
                            bloco, re.S):
                        d.setdefault(am.group(1).lower(), re.sub(r"\s+", " ", am.group(2)).strip())
                    atributos[m.group(1)] = d
                print("      %d BioSample lidos" % len(atributos), flush=True)
        except Exception as e:
            erro = "ao ler os BioSample: %s" % e
    if erro:
        print("   a rede falhou %s" % erro)
        print("   o que ja veio foi guardado em %s; rode de novo para continuar" % CACHE)
    sp_do_genoma = {r["genome"]: r["species"] for r in gfeat}
    def num(v):
        m = re.search(r"-?\d+(?:[.,]\d+)?", v or "")
        return float(m.group(0).replace(",", ".")) if m else None
    linhas = []
    for r in gfeat:
        g = r["genome"]; sam = bios.get(g, "")
        d = atributos.get(sam, {})
        sp = sp_do_genoma[g]
        sp = a if sp == b else sp
        linhas.append([g, sam, sp, GEN.get(sp, ""), AMB.get(sp, "")]
                      + [d.get(k, "") for k in ATRIBUTOS])
    with open(os.path.join(SAIDA, "sitios_biosample.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genoma", "biosample", "especie", "genero", "habitat"] + ATRIBUTOS)
        w.writerows(linhas)
    # resumo por habitat
    def coleta(hab, chaves):
        vs = []
        for l in linhas:
            if l[4] != hab:
                continue
            for k in chaves:
                v = num(l[5 + ATRIBUTOS.index(k)]) if k in ATRIBUTOS else None
                if v is not None:
                    vs.append(v); break
        return vs
    with open(os.path.join(SAIDA, "resumo_por_habitat.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["habitat", "genomas", "com_temperatura", "temp_min", "temp_max",
                    "com_pH", "pH_min", "pH_max"])
        print("\n   %-26s %7s %7s %-14s %7s %-12s"
              % ("habitat", "genomas", "com T", "T (min-max)", "com pH", "pH (min-max)"))
        for hab in HAB:
            n = sum(1 for l in linhas if l[4] == hab)
            t = coleta(hab, ["temperature", "temp"]); p = coleta(hab, ["ph"])
            w.writerow([hab, n, len(t),
                        "%.1f" % min(t) if t else "", "%.1f" % max(t) if t else "",
                        len(p), "%.2f" % min(p) if p else "", "%.2f" % max(p) if p else ""])
            print("   %-26s %7d %7d %-14s %7d %-12s"
                  % (hab[:26], n, len(t),
                     ("%.1f-%.1f" % (min(t), max(t))) if t else "-", len(p),
                     ("%.2f-%.2f" % (min(p), max(p))) if p else "-"))

alvo = os.path.join(SAIDA, "ambientes_sitios_uba184.zip")
with zipfile.ZipFile(alvo, "w", zipfile.ZIP_DEFLATED) as z:
    for f in sorted(os.listdir(SAIDA)):
        if f.endswith(".tsv") or f.endswith(".txt"):
            z.write(os.path.join(SAIDA, f), f)
print("\narquivos em %s" % SAIDA)
print("pacote: %s" % alvo)
print("\nTERMINOU")
