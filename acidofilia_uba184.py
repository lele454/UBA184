#!/usr/bin/env python3
"""As arqueias de mina sao acidofilas? Tres evidencias independentes.

[1] pH medido nas amostras de onde sairam os genomas (BioSample).
[2] pH otimo previsto pelo genoma (GenomeSPOT), com arqueias cultivadas de pH conhecido
    como controle. Se os controles nao se separarem, a previsao e descartada.
[3] Genes ligados a acidez e metais (KOfam): os 5 generos contra os parentes.
Na primeira vez cria um ambiente proprio em ~/.genomespot (Python 3.11).
Pode ser interrompido e retomado.

Uso:
    python3 ~/Downloads/acidofilia_uba184.py
"""
import argparse
import csv
import glob
import io
import json
import os
import re
import shutil
import statistics as st
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

# UBA184_DATA aponta para a pasta UBA184; aqui HD e a pasta-mae dela
HD = os.path.dirname(os.environ.get("UBA184_DATA", "data/UBA184"))
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport?"
SPOT = os.path.expanduser("~/.genomespot")
FOCUS = {"JAMCUS01": "Duriniplasma", "JAJYEA01": "Gimliplasma", "JAJZYH01": "Baliniplasma",
         "JAKAAX01": "Gloiniplasma", "JAKIWV01": "Elrondiplasma"}
# Classe pelo pH otimo de cultivo: acid <= 3; mid 4 a 5,5; neutral 6,5 a 8
CONTROLS = [("acid", "Thermoplasma acidophilum"), ("acid", "Thermoplasma volcanium"),
            ("acid", "Picrophilus oshimae"), ("acid", "Ferroplasma acidiphilum"),
            ("acid", "Cuniculiplasma divulgatum"), ("acid", "Acidiplasma aeolicum"),
            ("acid", "Sulfolobus acidocaldarius"), ("mid", "Aciduliprofundum boonei"),
            ("mid", "Candidatus Nitrosotalea devaniterrae"),
            ("neutral", "Methanomassiliicoccus luminyensis"),
            ("neutral", "Candidatus Methanomethylophilus alvi"),
            ("neutral", "Nitrososphaera viennensis"), ("neutral", "Methanosarcina mazei"),
            ("neutral", "Archaeoglobus fulgidus")]
KOS = """K01546 K01547 K01548 K03498 K03499 K03281 K01673 K01674 K01585 K03316 K01551 K03325
K03893 K03741 K07755 K00520 K17686 K01533 K16264 K15726 K07787 K04564 K03386 K13993
K04043""".split()
DOMAIN = set()
RUN = re.compile(r"\b[SED]RR\d{5,}\b")
SAMPLE = re.compile(r"\bSAM(?:N|EA|D)\d{5,}\b")


def ok(p):
    return os.path.exists(p) and os.path.getsize(p) > 0


def find_bin(names, stop=True):
    for n in names:
        if shutil.which(n):
            return shutil.which(n)
        for b in ("~/micromamba", "~/.local/share/mamba", "~/miniconda3", "~/miniforge3"):
            hit = sorted(glob.glob(os.path.expanduser(f"{b}/envs/*/bin/{n}")))
            if hit:
                return hit[0]
    if stop:
        sys.exit(f"ERRO: nao achei {' / '.join(names)}.")


def num(x, d=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def table(p):
    if not ok(p):
        sys.exit("ERRO: nao achei " + p + " (o HD esta montado?)")
    with open(p, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(p, head, rows):
    with open(p, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def get(url, data=None, tries=3):
    """Corpo da resposta; b'' se o servidor diz que nao ha nada; None se falhou."""
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, data=data, timeout=180) as fh:
                body = fh.read()
            time.sleep(0.4)
            return body
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return b""
            err = e
        except OSError as e:
            err = e
        time.sleep(4 * (i + 1))
    print(f"  aviso: sem resposta de {url.split('/')[2]}: {err}")
    return None


def eutils(tool, **par):
    return get(EUTILS + tool, urllib.parse.urlencode(dict(par, tool="uba184")).encode())


def thresholds(root):
    root = os.path.expanduser(root)
    for sub in ("", "*/"):
        ko, pr = glob.glob(f"{root}/{sub}ko_list"), glob.glob(f"{root}/{sub}profiles")
        if ko and pr:
            with open(ko[0], encoding="utf-8") as fh:
                T = {r["knum"]: (num(r["threshold"]), r["score_type"]) for r in
                     csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)}
            DOMAIN.update(k for k, v in T.items() if v[1] == "domain")
            return {k: v[0] for k, v in T.items()}, pr[0]
    sys.exit(f"ERRO: nao achei ko_list e profiles/ em {root}. Use --kofam.")


def scan(ko, faa, profiles, out, hmmsearch, cpu):
    """proteina -> (escore da sequencia, E-valor)."""
    tbl = f"{out}/{ko}.tbl"
    if not ok(tbl):
        subprocess.run([hmmsearch, "--tblout", tbl + ".part", "-T", "0", "--cpu", str(cpu),
                        "-o", os.devnull, f"{profiles}/{ko}.hmm", faa], check=True)
        os.replace(tbl + ".part", tbl)
    with open(tbl) as fh:
        c = [x.split() for x in fh if not x.startswith("#")]
    col = 8 if ko in DOMAIN else 5          # mesmo escore que o KOfam compara ao limiar
    return {x[0]: (float(x[col]), float(x[4])) for x in c}


def fasta(p):
    d, k = {}, None
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                k = line[1:].split()[0]
                d[k] = []
            else:
                d[k].append(line.strip().replace("*", ""))
    return {k: "".join(v) for k, v in d.items()}


def load(p):
    return json.load(open(p)) if ok(p) else {}


# ---------------------------------------------------------------- 1. pH medido
def parse_ph(text):
    """'2.65', '2.3-2.9' ou '~3' -> media; None se nao for pH plausivel."""
    v = [float(x) for x in re.findall(r"\d+(?:\.\d+)?", text.replace(",", "."))][:2]
    return sum(v) / len(v) if v and all(0 <= x <= 14 for x in v) else None


def read_samples(ids, cache):
    todo = sorted(i for i in ids if i not in cache)
    for i in range(0, len(todo), 100):
        b = eutils("efetch.fcgi", db="biosample", id=",".join(todo[i:i + 100]), retmode="xml")
        if not b:
            continue
        try:
            root = ET.fromstring(b)
        except ET.ParseError:
            continue
        for bs in root.iter("BioSample"):
            ph = None
            for a in bs.iter("Attribute"):
                names = {(a.get(k) or "").lower().strip() for k in
                         ("attribute_name", "harmonized_name", "display_name")}
                if any(re.fullmatch(r"(?:.*[ _(])?ph\)?(?:[ _].*)?", n) for n in names):
                    ph = parse_ph(a.text or "") if ph is None else ph
            txt = ET.tostring(bs, encoding="unicode")
            if ph is None:
                m = re.search(r"\bpH\s*(?:of|:|=|~|is)?\s*(\d+(?:\.\d+)?)", txt)
                ph = parse_ph(m.group(1)) if m else None
            own = {bs.get("accession")} | {x.text for x in bs.iter("Id") if x.text}
            for acc in own & set(todo):
                cache[acc] = {"ph": ph, "runs": sorted(set(RUN.findall(txt))),
                              "samples": sorted(set(SAMPLE.findall(txt)) - own)}


def run_sample(run, cache):
    """Amostra de um run: ENA, ou SRA se o ENA nao responder."""
    if run in cache:
        return cache[run]
    b = get(ENA + urllib.parse.urlencode({"accession": run, "result": "read_run",
            "fields": "run_accession,sample_accession", "format": "tsv"}))
    s = SAMPLE.findall((b or b"").decode())
    if not s:
        b = eutils("esearch.fcgi", db="sra", term=run, retmode="json")
        try:
            i = json.loads(b)["esearchresult"]["idlist"]
            b = eutils("efetch.fcgi", db="sra", id=",".join(i), rettype="runinfo",
                       retmode="text") if i else b""
            s = SAMPLE.findall((b or b"").decode())
        except (TypeError, ValueError, KeyError):
            s = []
    if s:
        cache[run] = s[0]
    return s[0] if s else None


def measured_ph(rows, gdir, out):
    print(f"\n[1/3] pH medido: {len(rows)} genomas dos 5 generos", flush=True)
    fs, fr, fg = (f"{out}/cache_{x}.json" for x in ("samples", "runs", "genbank"))
    S, R, B = load(fs), load(fr), load(fg)
    read_samples({r["biosample"] for r in rows if r["biosample"]}, S)
    link = {}
    for n, r in enumerate(rows, 1):
        acc = re.sub(r"^(GB|RS)_", "", r["accession"])
        me = S.get(r["biosample"], {})
        src, runs = set(me.get("samples", [])), set(me.get("runs", []))
        if not src and me.get("ph") is None and ok(f"{gdir}/{acc}.fna"):
            if acc not in B:
                with open(f"{gdir}/{acc}.fna") as fh:
                    c = fh.readline()[1:].split()[0]
                t = eutils("efetch.fcgi", db="nuccore", id=c, rettype="gb", retmode="text",
                           seq_start=1, seq_stop=50)
                if t is not None:
                    B[acc] = sorted(set(RUN.findall(t.decode("utf-8", "replace"))))
            runs |= set(B.get(acc, []))
        src |= {s for s in (run_sample(x, R) for x in sorted(runs)[:10]) if s}
        link[r["accession"]] = src
        if n % 20 == 0 or n == len(rows):
            print(f"  {n}/{len(rows)}", flush=True)
            for f, d in ((fr, R), (fg, B)):
                json.dump(d, open(f, "w"))
    read_samples(set().union(*link.values()) if link else set(), S)
    json.dump(S, open(fs, "w"))
    res, tab = defaultdict(dict), []
    for r in rows:
        g = r["genus"].replace("g__", "")
        src = sorted(link[r["accession"]]) or [r["biosample"]]
        got = {s: S[s]["ph"] for s in src if S.get(s, {}).get("ph") is not None}
        if not got and S.get(r["biosample"], {}).get("ph") is not None:
            got = {r["biosample"]: S[r["biosample"]]["ph"]}
        res[g].update(got)
        tab.append([r["accession"], FOCUS[g], r["species"], r["environment"], r["location"],
                    ";".join(src), ";".join(f"{v:g}" for v in got.values())])
    write(f"{out}/measured_ph.tsv", ["genome", "genus", "gtdb_species", "environment",
          "location", "source_samples", "measured_pH"], tab)
    have = {g: sum(1 for t in tab if t[1] == FOCUS[g] and t[6]) for g in FOCUS}
    return res, have


# ------------------------------------------------------------- 2. pH previsto
def setup_spot():
    """Ambiente com as versoes que o GenomeSPOT exige."""
    py, repo = f"{SPOT}/env/bin/python", f"{SPOT}/GenomeSPOT"
    test = [py, "-c", "import sklearn, hmmlearn, genome_spot; "
            "assert sklearn.__version__ == '1.2.2'"]
    if ok(py) and os.path.isdir(repo + "/models") and subprocess.run(
            test, capture_output=True, cwd=SPOT).returncode == 0:
        return py, repo + "/models"
    os.makedirs(SPOT, exist_ok=True)
    print("  Instalando o GenomeSPOT em", SPOT, "(so na primeira vez)", flush=True)
    log = open(f"{SPOT}/install.log", "w")

    def do(cmd):
        if subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode:
            sys.exit(f"ERRO na instalacao ({' '.join(cmd[:3])}). Me mande o fim de "
                     f"{SPOT}/install.log")
    if not os.path.isdir(repo + "/models"):
        shutil.rmtree(repo, ignore_errors=True)
        do([find_bin(["git"]), "clone", "--depth", "1",
            "https://github.com/cultivarium/GenomeSPOT", repo])
    if not ok(py):
        shutil.rmtree(f"{SPOT}/env", ignore_errors=True)
        p311 = shutil.which("python3.11")
        mamba = next((x for x in map(shutil.which, ("micromamba", "mamba", "conda")) if x), None) \
            or next((x for x in map(os.path.expanduser, ("~/.local/bin/micromamba",
                    "~/bin/micromamba", "~/miniconda3/bin/conda")) if os.path.exists(x)), None)
        if mamba:
            do([mamba, "create", "-y", "-p", f"{SPOT}/env", "--override-channels", "-c",
                "conda-forge", "python=3.11", "pip"])
        elif p311:
            do([p311, "-m", "venv", f"{SPOT}/env"])
        else:
            sys.exit("ERRO: preciso do micromamba/conda ou do python3.11.")
    do([py, "-m", "pip", "install", "scikit-learn==1.2.2", "hmmlearn==0.3.0", "numpy<2",
        "pandas<2.3", "biopython>=1.83", "bacdive>=0.2", repo])
    if subprocess.run(test, stdout=log, stderr=subprocess.STDOUT, cwd=SPOT).returncode:
        sys.exit(f"ERRO: o GenomeSPOT nao abriu. Me mande o fim de {SPOT}/install.log")
    return py, repo + "/models"


def controls(cdir, prodigal):
    os.makedirs(cdir, exist_ok=True)
    got = []
    for cls, name in CONTROLS:
        base = f"{cdir}/{name.replace('Candidatus ', '').replace(' ', '_')}"
        if not ok(base + ".fna"):
            acc = None
            for q in ("?filters.reference_only=true&page_size=5", "?page_size=20"):
                b = get(DATASETS + "taxon/" + urllib.parse.quote(name) + "/dataset_report" + q)
                try:
                    acc = next((r["accession"] for r in json.loads(b or b"{}").get(
                        "reports", [])), None)
                except (ValueError, KeyError):
                    acc = None
                if acc:
                    break
            b = acc and get(DATASETS + f"accession/{acc}/download"
                            "?include_annotation_type=GENOME_FASTA")
            try:
                z = zipfile.ZipFile(io.BytesIO(b or b""))
                n = next(x for x in z.namelist() if x.endswith(".fna"))
                with open(base + ".fna", "wb") as fh:
                    fh.write(z.read(n))
            except (zipfile.BadZipFile, StopIteration):
                print(f"  aviso: nao baixei o controle {name}")
                continue
        if not ok(base + ".faa"):
            r = subprocess.run([prodigal, "-i", base + ".fna", "-a", base + ".part", "-p",
                                "single", "-q", "-o", os.devnull])
            if r.returncode:
                print(f"  aviso: o prodigal falhou em {name}")
                continue
            os.replace(base + ".part", base + ".faa")
        got.append((os.path.basename(base), cls, base + ".fna", base + ".faa"))
    return got


def predict(jobs, py, models, wd, cpu):
    """{nome: {alvo: (valor, erro, novidade)}}"""
    os.makedirs(wd, exist_ok=True)

    def one(j):
        name, _, fna, faa = j
        out = f"{wd}/{name}"
        if not ok(out + ".predictions.tsv"):
            with open(faa) as a, open(out + ".faa", "w") as b:
                b.write(a.read().replace("*", ""))
            r = subprocess.run([py, "-m", "genome_spot.genome_spot", "--models", models,
                                "--contigs", fna, "--proteins", out + ".faa", "--output", out],
                               capture_output=True, text=True, cwd=SPOT,
                               env=dict(os.environ, OMP_NUM_THREADS="1"))
            os.remove(out + ".faa")
            if r.returncode or not ok(out + ".predictions.tsv"):
                return name, None, r.stderr.strip()[-300:]
        with open(out + ".predictions.tsv") as fh:
            return name, {r["target"]: (r["value"], r["error"], r["is_novel"]) for r in
                          csv.DictReader(fh, delimiter="\t")}, ""
    P = {}
    with ThreadPoolExecutor(cpu) as ex:
        for n, (name, p, err) in enumerate(ex.map(one, jobs), 1):
            if p is None:
                print(f"  aviso: sem previsao para {name}: {err}")
            else:
                P[name] = p
            if n % 20 == 0 or n == len(jobs):
                print(f"  {n}/{len(jobs)}", flush=True)
    return P


def auc(low, high):
    """Chance de um acidofilo ter pH previsto menor que um neutro."""
    return sum((a < b) + .5 * (a == b) for a in low for b in high) / (len(low) * len(high))


# -------------------------------------------------------------------- 3. genes
def genes(tips_, faa_dir, kofam, out, hmmsearch, cpu):
    thr, prof = thresholds(kofam)
    names = {}
    ko = next(x for s in ("", "*/") for x in glob.glob(f"{os.path.expanduser(kofam)}/{s}ko_list"))
    with open(ko, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            names[r["knum"]] = r["definition"]
    allf = f"{out}/tips.faa"
    if not ok(allf):
        with open(allf + ".part", "w") as w:
            for t in tips_:
                for k, s in fasta(f"{faa_dir}/{t}.faa").items():
                    w.write(f">{t}|{k}\n{s}\n")
        os.replace(allf + ".part", allf)
    os.makedirs(f"{out}/hmm", exist_ok=True)
    H = {}
    for k in KOS:
        if not os.path.exists(f"{prof}/{k}.hmm") or not thr.get(k):
            print(f"  aviso: {k} sem perfil ou limiar; fora da comparacao")
            continue
        H[k] = {p.split("|")[0] for p, (s, _) in
                scan(k, allf, prof, f"{out}/hmm", hmmsearch, cpu).items() if s >= thr[k]}
    return H, names


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=f"{HD}/UBA184")
    ap.add_argument("--kofam", default="~/db/kofam")
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    base, out = a.base, f"{a.base}/07_acidofilia"
    G = [r for r in table(f"{base}/00_censo/uba184_genomes_env.tsv") if r["quality"] == "HQ"]
    T = [r for r in table(f"{base}/04_arvore/tree_tips.tsv") if r["species"] != "outgroup"]
    hmmsearch, prodigal = find_bin(["hmmsearch"]), find_bin(["prodigal"])
    thresholds(a.kofam)
    os.makedirs(out, exist_ok=True)

    rows = [r for r in G if r["genus"].replace("g__", "") in FOCUS]
    ph, have = measured_ph(rows, f"{base}/01_genomas_hq", out)

    print("\n[2/3] pH previsto pelo genoma", flush=True)
    py, models = setup_spot()
    ctl = controls(f"{out}/controls", prodigal)
    jobs, meta = list(ctl), {c[0]: c[1] for c in ctl}
    for r in T:
        acc = re.sub(r"_(\d+)$", r".\1", r["tip"])
        fna, faa = f"{base}/01_genomas_hq/{acc}.fna", f"{base}/02_proteinas/{acc}.faa"
        if ok(fna) and ok(faa):
            jobs.append((r["tip"], "order", fna, faa))
    P = predict(jobs, py, models, f"{out}/genomespot", a.cpu)
    info = {r["tip"]: r for r in T}
    write(f"{out}/predicted_conditions.tsv", ["genome", "group", "species", "environment"]
          + [f"{t}{x}" for t in ("ph_optimum", "ph_min", "ph_max", "temperature_optimum",
             "salinity_optimum", "oxygen") for x in ("", "_error", "_novel")],
          [[n, meta.get(n) or FOCUS.get(info[n]["genus"][3:], info[n]["genus"][3:]),
            info.get(n, {}).get("species", n), info.get(n, {}).get("main_environment", "control")]
           + [x for t in ("ph_optimum", "ph_min", "ph_max", "temperature_optimum",
              "salinity_optimum", "oxygen") for x in P[n].get(t, ("", "", ""))] for n in P])

    print("\n[3/3] Genes de acidez e metais", flush=True)
    H, names = genes([r["tip"] for r in T], f"{base}/04_arvore/faa", a.kofam, out, hmmsearch,
                     a.cpu)
    MINE = "acid mine / tailings"
    grp = defaultdict(list)
    for r in T:
        g = r["genus"][3:]
        if g in FOCUS:
            grp[FOCUS[g]].append(r["tip"])
        elif r["main_environment"] == MINE:
            grp["outras de mina"].append(r["tip"])
        elif r["main_environment"].startswith("hot"):
            grp["fonte termal"].append(r["tip"])
        else:
            grp["solo, turfa e agua"].append(r["tip"])
    cols = list(FOCUS.values()) + ["outras de mina", "solo, turfa e agua", "fonte termal"]
    write(f"{out}/acid_metal_genes.tsv", ["ko", "definition"] + cols,
          [[k, names.get(k, "")] + [f"{sum(t in H[k] for t in grp[c])}/{len(grp[c])}"
                                    for c in cols] for k in H])

    print("\n=== RESUMO ===")
    print("pH MEDIDO (amostras distintas com pH; genomas com pH/total)")
    for g, n in FOCUS.items():
        v = sorted(ph[g].values())
        tot = sum(r["genus"] == "g__" + g for r in rows)
        print(f"  {n:14s}" + (f"{len(v):3d} amostras; {have[g]}/{tot} genomas; mediana "
              f"{st.median(v):.2f} ({v[0]:g} a {v[-1]:g}); pH<=4 em {sum(x <= 4 for x in v)}, "
              f"pH<=3 em {sum(x <= 3 for x in v)}" if v else f"  sem pH (0/{tot} genomas)"))

    val = {n: float(P[n]["ph_optimum"][0]) for n in P}
    print("\npH OTIMO PREVISTO")
    byc = defaultdict(list)
    for n, cls in meta.items():
        if n in val:
            byc[cls].append(val[n])
            print(f"  controle {cls:8s}{n:38s}{val[n]:5.2f}")
    good = False
    if byc["acid"] and byc["neutral"]:
        x = auc(byc["acid"], byc["neutral"])
        good = x >= .9
        print(f"  Controles acidos x neutros: AUC {x:.2f} -> "
              + ("a previsao serve" if good else "a previsao NAO separa; nao usar"))
    else:
        print("  Controles insuficientes: nao usar a previsao")
    cut = (st.median(byc["acid"]) + st.median(byc["neutral"])) / 2 if good else None
    if cut:
        print(f"  Corte (meio entre as medianas dos controles): {cut:.2f}")
    for c in cols:
        v = [(val[t], P[t]["ph_optimum"]) for t in grp[c] if t in val]
        if v:
            x = [i[0] for i in v]
            print(f"  {c:20s} n={len(x):2d} mediana {st.median(x):.2f} ({min(x):.2f} a "
                  f"{max(x):.2f}); novidade em {sum(i[1][2] == 'True' for i in v)}"
                  + (f"; abaixo do corte {sum(i < cut for i in x)}/{len(x)}" if cut else ""))

    print("\nGENES (especies com o gene)")
    print("  " + " ".join(["KO    "] + [c[:9].rjust(9) for c in cols]) + "  definicao")
    for k in H:
        if any(t in H[k] for c in cols for t in grp[c]):
            print("  " + " ".join([k] + [f"{sum(t in H[k] for t in grp[c])}/{len(grp[c])}".rjust(9)
                  for c in cols]) + "  " + names.get(k, "")[:60])
    none = [k for k in H if not any(t in H[k] for c in cols for t in grp[c])]
    if none:
        print("  Em nenhuma especie:", ", ".join(none))

    print("\nVEREDITO (criterios fixados antes)")
    for g, n in FOCUS.items():
        v = list(ph[g].values())
        m = ("sem dado" if len(v) < 3 else "acido" if sum(x <= 4 for x in v) >= .8 * len(v)
             else "nao so acido")
        x = [val[t] for t in grp[n] if t in val]
        p = ("sem dado" if not cut or not x else
             "acidofilo" if sum(i < cut for i in x) > len(x) / 2 else "nao acidofilo")
        print(f"  {n:14s} pH medido: {m:13s} previsao: {p:14s} -> " + (
            "ACIDOFILO PROVAVEL" if m == "acido" and p == "acidofilo" else
            "NAO SUSTENTADO" if p == "nao acidofilo" or m == "nao so acido" else "INCONCLUSIVO"))
    print("\nArquivos em:", out)
    print("=== TERMINADO: acidofilia_uba184.py ===")


if __name__ == "__main__":
    main()
