#!/usr/bin/env python3
"""Lutacidiplasmatales: leituras brutas dos genomas tipo, ausencias e arvore de AprA.

[1] Genomas alternativos: por que cada genoma das 3 especies passa ou nao nos criterios.
[2] Leituras brutas: runs ligados a cada genoma tipo (BioSample e GenBank -> ENA/SRA).
[3] Ausencias: em genoma sem aprA ou dsrAB, ha homologo abaixo do limiar que se parece
    mais com o alvo do que com os paralogos? Se ha, a ausencia e "duvidosa".
[4] Arvore de AprA com referencias, para testar se os tipos A e B sao linhagens.
Reaproveita os resultados do piloto. Pode ser interrompido e retomado.

Uso:
    python3 ~/Downloads/tipos_e_apra_uba184.py
"""
import argparse
import csv
import glob
import gzip
import io
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from collections import Counter, defaultdict

# UBA184_DATA aponta para a pasta UBA184; aqui HD e a pasta-mae dela
HD = os.path.dirname(os.environ.get("UBA184_DATA", "data/UBA184"))
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ENA = "https://www.ebi.ac.uk/ena/portal/api/filereport?"
ALT = ["JAKIWV01 sp963773945", "Lutacidiplasma sp050011355", "Lutacidiplasma sp963809035"]
ALT_ACC = ["GCA_049581325.1", "GCA_050011355.1", "GCA_049583835.1"]
DOMAIN = set()
CUT_B = 155             # aprB: tipo A acima, tipo B abaixo (corte escolhido nos dados)
APRA, DSR = ["K00394"], ["K11180", "K11181"]
PARALOGS = {"aprA": ["K00239", "K00244", "K00278", "K18209"],
            "dsrAB": ["K00392", "K00381", "K00366", "K00362", "K00385"]}
REFS = [("SRB", "Nitratidesulfovibrio vulgaris"), ("SRB", "Desulforamulus reducens"),
        ("SRB", "Syntrophobacter fumaroxidans"), ("SRB", "Thermodesulfovibrio yellowstonii"),
        ("SRB", "Desulfotalea psychrophila"), ("SRA", "Archaeoglobus fulgidus"),
        ("SRA", "Archaeoglobus profundus"), ("SRA_cren", "Caldivirga maquilingensis"),
        ("SRA_cren", "Pyrobaculum calidifontis"), ("SOB_I", "Allochromatium vinosum"),
        ("SOB_I", "Candidatus Pelagibacter ubique"), ("SOB_II", "Chlorobaculum tepidum"),
        ("SOB_II", "Thiobacillus denitrificans")]
RUN = re.compile(r"\b[SED]RR\d{5,}\b")
SAMPLE = re.compile(r"\b(?:SAM(?:N|EA|D)\d{5,}|[SED]RS\d{5,}|[SED]RX\d{5,})\b")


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


# ---------------------------------------------------------------- 1. alternativas
def alternatives(meta):
    print("\n[1/4] Genomas alternativos para o tipo")
    csv.field_size_limit(10**8)
    rows, bios = [], {}
    with gzip.open(meta, "rt", encoding="utf-8", errors="replace", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        pre = "checkm2_" if "checkm2_completeness" in rd.fieldnames else "checkm_"
        for r in rd:
            if "o__Lutacidiplasmatales" not in r["gtdb_taxonomy"]:
                continue
            acc = re.sub(r"^(GB|RS)_", "", r["accession"])
            bios[acc] = r.get("ncbi_biosample", "")
            s = r["gtdb_taxonomy"].split("s__")[-1]
            if s not in ALT:
                continue
            v = {"compl": num(r[pre + "completeness"]), "cont": num(r[pre + "contamination"], 99),
                 "16S": num(r["ssu_length"]), "tRNA": num(r["trna_aa_count"]),
                 "contigs": num(r["contig_count"], 1e9), "N50": num(r["n50_contigs"]),
                 "maior": num(r["longest_contig"])}
            bad = [k for k, f in (("compl", v["compl"] <= 90), ("cont", v["cont"] >= 5),
                                  ("16S", v["16S"] < 1100), ("tRNA", v["tRNA"] < 17),
                                  ("contigs", v["contigs"] >= 100), ("N50", v["N50"] <= 25000),
                                  ("maior", v["maior"] <= 100000)) if f]
            rows.append((s, acc, v, bad))
    for s in ALT:
        print(" ", s)
        for _, acc, v, bad in sorted((r for r in rows if r[0] == s),
                                     key=lambda r: (len(r[3]), -r[2]["compl"])):
            print(f"    {acc} compl {v['compl']:.1f} cont {v['cont']:.1f} 16S {v['16S']:.0f} "
                  f"tRNA {v['tRNA']:.0f} contigs {v['contigs']:.0f} N50 {v['N50']:.0f} -> "
                  + ("APTO" if not bad else "falha: " + ", ".join(bad)))
    return bios


# ------------------------------------------------------------------- 2. leituras
def runs_of(acc, cache):
    """[(run, estrategia, fonte, bases)] de amostra, experimento, run ou projeto."""
    if acc in cache:
        return cache[acc]
    q = urllib.parse.urlencode({"accession": acc, "result": "read_run", "format": "tsv",
        "fields": "run_accession,library_strategy,library_source,base_count"})
    body, out = get(ENA + q), None
    if body is not None:
        out = [[r["run_accession"], r["library_strategy"], r["library_source"],
                num(r["base_count"])]
               for r in csv.DictReader(io.StringIO(body.decode()), delimiter="\t")
               if r.get("run_accession")] if body.strip() else []
    if not out:                                   # ENA vazio ou fora do ar: confere no SRA
        s = eutils("esearch.fcgi", db="sra", term=acc, retmode="json", retmax=500)
        try:
            ids = json.loads(s)["esearchresult"]["idlist"]
            out = out or []
            if ids:
                b = eutils("efetch.fcgi", db="sra", id=",".join(ids), rettype="runinfo",
                           retmode="text")
                out = [[r["Run"], r["LibraryStrategy"], r["LibrarySource"], num(r["bases"])]
                       for r in csv.DictReader(io.StringIO(b.decode())) if r.get("Run")
                       and r["Run"] != "Run"]
        except (TypeError, ValueError, KeyError, AttributeError):
            pass                                  # sem as duas fontes, continua None
    if out is not None:
        cache[acc] = out
    return out


def shotgun(runs):
    return [r for r in runs or [] if r[1].upper() not in ("AMPLICON", "RNA-SEQ")
            and "TRANSCRIPT" not in r[2].upper()]


def linked_ids(acc, bios, gdir):
    """Runs e amostras citados no BioSample do MAG e no registro GenBank."""
    txt, own, failed = "", bios.get(acc, ""), []
    if own:
        b = eutils("efetch.fcgi", db="biosample", id=own, retmode="xml")
        failed += ["BioSample"] if b is None else []
        txt += (b or b"").decode("utf-8", "replace")
    fna = f"{gdir}/{acc}.fna"
    if ok(fna):
        with open(fna) as fh:
            contig = fh.readline()[1:].split()[0]
        b = eutils("efetch.fcgi", db="nuccore", id=contig, rettype="gb", retmode="text",
                   seq_start=1, seq_stop=50)
        failed += ["GenBank"] if b is None else []
        txt += (b or b"").decode("utf-8", "replace").split("\nORIGIN")[0]
    else:
        failed.append("GenBank (sem .fna)")
    return sorted(set(RUN.findall(txt))), sorted(set(SAMPLE.findall(txt)) | {own} - {""}), failed


def reads(cands, bios, gdir, proj, out):
    print(f"\n[2/4] Leituras brutas de {len(cands)} genomas")
    cf = f"{out}/cache_runs.json"
    cache = json.load(open(cf)) if ok(cf) else {}
    rows = []
    for sp, acc, role in cands:
        runs, samples, failed = linked_ids(acc, bios, gdir)
        found, missing = {}, 0
        for x in runs[:30] + samples[:30]:
            r = runs_of(x, cache)
            missing += r is None
            found.update({k[0]: k for k in shotgun(r)})
        pr = []
        if found:
            st = "SIM"
        else:
            pr = runs_of(proj.get(acc, ""), cache) if proj.get(acc) else []
            missing += pr is None
            pr = shotgun(pr)
            st = "SO NO PROJETO" if pr else "NAO ACHEI"
            if (failed or missing) and not pr:
                st = "NAO CONFERIDO"
        json.dump(cache, open(cf, "w"))
        rows.append([sp, acc, role, st, len(found), ";".join(sorted(found)[:20]),
                     ";".join(samples), proj.get(acc, ""), len(pr), ";".join(failed)])
        print(f"  {acc} {sp:30s} {st}" + (f" ({len(found)} runs)" if found else
              f" ({len(pr)} runs em {proj.get(acc)})" if pr else "")
              + (f" [falhou: {', '.join(failed)}]" if failed else ""), flush=True)
    write(f"{out}/raw_reads.tsv", ["species", "genome", "role", "raw_reads", "linked_runs",
          "runs", "linked_samples", "bioproject", "project_runs", "failed_sources"], rows)
    return rows


# ----------------------------------------------------------------- 3. ausencias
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


def absences(G, faa, thr, profiles, out, hmmsearch, cpu):
    print("\n[3/4] Ausencias de aprA e dsrAB", flush=True)
    state, rows, best_ko = {}, [], {}
    for name, target in (("aprA", APRA), ("dsrAB", DSR)):
        par = [k for k in PARALOGS[name] if os.path.exists(f"{profiles}/{k}.hmm")]
        print(f"  {name}: paralogos usados: {', '.join(par)}")
        H = {k: scan(k, faa, profiles, out, hmmsearch, cpu) for k in target + par}
        doubt = defaultdict(list)
        full = {k: set() for k in target}
        for p in set().union(*(H[k] for k in target)):
            sc = {k: H[k][p][0] for k in H if p in H[k]}
            top = max(sc, key=sc.get)
            best_ko[(name, p)] = top
            a, t = p.split("|")[0], max((k for k in target if k in sc), key=sc.get)
            if sc[t] >= thr[t]:
                full[t].add(a)
            elif top in target and H[t][p][1] <= 1e-10:
                doubt[a].append((sc[t] / thr[t], p, t))
        for a in G:
            n = sum(a in full[k] for k in target)
            state[(a, name)] = ("presente" if n == len(target) else
                                "duvidoso" if n or doubt[a] else "ausente")
            d = max(doubt[a], default=(0, "", ""))
            rows.append([a, G[a], name, state[(a, name)], n, d[1].split("|")[-1], d[2],
                         f"{d[0]:.2f}"])
    write(f"{out}/absence_check.tsv", ["genome", "species", "marker", "state",
          "subunits_above_threshold", "best_weak_protein", "ko", "fraction_of_threshold"], rows)
    return state, best_ko


# --------------------------------------------------------------- 4. arvore de AprA
def reference_proteomes(rdir):
    os.makedirs(rdir, exist_ok=True)
    got = []
    for group, name in REFS:
        f = f"{rdir}/{name.replace(' ', '_')}.faa"
        if not ok(f):
            acc = None
            for q in ("?filters.reference_only=true&page_size=5", "?page_size=20"):
                b = get(DATASETS + "taxon/" + urllib.parse.quote(name) + "/dataset_report" + q)
                try:
                    accs = [r["accession"] for r in json.loads(b or b"{}").get("reports", [])]
                except (ValueError, KeyError):
                    accs = []
                acc = next((x for x in accs if x.startswith("GCF_")), None)
                if acc:
                    break
            b = acc and get(DATASETS + f"accession/{acc}/download"
                            "?include_annotation_type=PROT_FASTA")
            try:
                z = zipfile.ZipFile(io.BytesIO(b or b""))
                n = next(x for x in z.namelist() if x.endswith(".faa"))
                with open(f, "wb") as fh:
                    fh.write(z.read(n))
            except (zipfile.BadZipFile, StopIteration):
                print(f"  aviso: sem proteoma de {name}")
                continue
        got.append((group, name.replace("Candidatus ", "").replace(" ", "_"), f))
    return got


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


def pick_apra(G, env, hits, faa, dsr_genomes):
    """Uma copia de AprA por especie e tipo, com o par aprB vizinho."""
    H = defaultdict(list)
    for r in hits:
        if r["marker"] in ("aprA", "aprB"):
            c, n = r["protein"].rsplit("_", 1)
            H[(r["accession"], c, r["marker"])].append((int(n), float(r["score"]), r["protein"]))
    best = {}
    for (a, c, m), L in H.items():
        if m != "aprA" or a not in G:
            continue
        for n, sc, p in L:
            pair = [x for x in H.get((a, c, "aprB"), []) if abs(x[0] - n) <= 3]
            if pair:
                t = "A" if max(x[1] for x in pair) >= CUT_B else "B"
                key = (G[a], t)
                if key not in best or sc > best[key][0]:
                    best[key] = (sc, f"{a}|{p}")
    want = {v[1] for v in best.values()}
    seqs, k = {}, None
    with open(faa) as fh:
        for line in fh:
            if line.startswith(">"):
                k = line[1:].strip()
                k = k if k in want else None
                if k:
                    seqs[k] = []
            elif k:
                seqs[k].append(line.strip())
    out = {}
    for (s, t), (_, p) in sorted(best.items()):
        lab = f"tipo{t}_{s.replace('s__', '').replace(' ', '_')}"
        out[lab] = {"seq": "".join(seqs[p]), "type": t, "env": env.get(s, ""),
                    "dsr": s in dsr_genomes, "protein": p}
    return out


def ref_apra(refs, outfaa, profiles, thr, wd, hmmsearch, cpu):
    """AprA das referencias: melhor perfil = aprA e escore >= metade do limiar."""
    out = {}
    for group, name, f in refs + [("Thermoplasmatota", os.path.basename(x)[:-4], x)
                                  for x in outfaa]:
        d = f"{wd}/{name}"
        os.makedirs(d, exist_ok=True)
        H = {k: scan(k, f, profiles, d, hmmsearch, cpu) for k in APRA + PARALOGS["aprA"]
             if os.path.exists(f"{profiles}/{k}.hmm")}
        good = [p for p, (s, _) in H["K00394"].items() if s >= .5 * thr["K00394"]
                and s >= max(H[k].get(p, (0, 0))[0] for k in H)]
        seqs = fasta(f) if good else {}
        for i, p in enumerate(sorted(good, key=lambda p: -H["K00394"][p][0])[:2]):
            out[f"{group}_{name}" + ("_2" if i else "")] = seqs[p]
    return out


def align_tree(seqs, wd, cpu):
    with open(f"{wd}/apra.faa", "w") as w:
        for k, s in seqs.items():
            w.write(f">{k}\n{s}\n")
    mafft = find_bin(["mafft"], stop=False)
    if mafft:
        with open(f"{wd}/apra.aln", "w") as w:
            r = subprocess.run([mafft, "--auto", "--quiet", "--thread", str(cpu), "apra.faa"],
                               cwd=wd, stdout=w)
    else:
        m = find_bin(["muscle"])
        r = subprocess.run([m, "-align", "apra.faa", "-output", "apra.aln"], cwd=wd,
                           stdout=subprocess.DEVNULL)
        if r.returncode:
            r = subprocess.run([m, "-in", "apra.faa", "-out", "apra.aln", "-quiet"], cwd=wd)
    if r.returncode or not ok(f"{wd}/apra.aln"):
        sys.exit("ERRO: o alinhamento de AprA falhou.")
    A = fasta(f"{wd}/apra.aln")
    L = len(next(iter(A.values())))
    keep = [i for i in range(L) if sum(s[i] == "-" for s in A.values()) <= len(A) / 2]
    with open(f"{wd}/apra.trim.aln", "w") as w:
        for k, s in A.items():
            w.write(f">{k}\n{''.join(s[i] for i in keep)}\n")
    print(f"  {len(A)} sequencias, {len(keep)} posicoes; IQ-TREE rodando", flush=True)
    iq = find_bin(["iqtree3", "iqtree2", "iqtree"])
    r = subprocess.run([iq, "-s", "apra.trim.aln", "-m", "MFP", "-mset", "LG,WAG,JTT", "-B",
                        "1000", "-alrt", "1000", "-T", str(cpu), "-seed", "1", "-redo",
                        "--prefix", "apra"], cwd=wd, stdout=subprocess.DEVNULL)
    if r.returncode or not ok(f"{wd}/apra.treefile"):
        sys.exit(f"ERRO: o IQ-TREE falhou. Me mande o fim de {wd}/apra.log")


class Node:
    def __init__(self):
        self.kids, self.name, self.len = [], "", 0.0


def newick(s):
    s, i = s.strip().rstrip(";"), 0

    def parse():
        nonlocal i
        n = Node()
        if s[i] == "(":
            while s[i] in "(,":
                i += 1
                n.kids.append(parse())
            i += 1
        m = re.compile(r"([^,():]*)(?::([-\d.eE+]+))?").match(s, i)
        n.name, i = m.group(1), m.end()
        n.len = float(m.group(2) or 0)
        return n
    return parse()


def tips(n):
    return [n.name] if not n.kids else [t for k in n.kids for t in tips(k)]


def analyse_tree(path, Q):
    with open(path) as fh:
        root = newick(fh.read())
    every = set(tips(root))
    A = {k for k in Q if Q[k]["type"] == "A"} & every
    B = {k for k in Q if Q[k]["type"] == "B"} & every
    splits, dist = [], {}

    def walk(n, up):
        """Biparticoes e distancias entre pontas."""
        if not n.kids:
            return {n.name: n.len}
        parts = [walk(k, n) for k in n.kids]
        for i, x in enumerate(parts):
            for y in parts[i + 1:]:
                for a, da in x.items():
                    for b, db in y.items():
                        dist[a, b] = dist[b, a] = da + db
        me = {t: d for p in parts for t, d in p.items()}
        if up is not None:
            splits.append((frozenset(me), n.name))
        return {t: d + n.len for t, d in me.items()}
    walk(root, None)

    def solid(lab):
        v = [num(x) for x in lab.split("/")]
        return len(v) == 2 and v[0] >= 80 and v[1] >= 95

    print("\nTipo A e tipo B sao linhagens separadas?")
    if A and B:
        clean = [(solid(l), l) for s, l in splits
                 if (B <= s and not A & s) or (A <= s and not B & s)]
        if clean:
            good, l = max(clean)
            print(f"  SIM, um ramo separa os dois por inteiro (suporte {l or 'sem valor'})"
                  + ("" if good else " -> MAS o suporte e baixo"))
        else:
            e, l, bad = min(((len(A & s) + len(B - s), l, (A & s) | (B - s)) if i == 0 else
                             (len(B & s) + len(A - s), l, (B & s) | (A - s))
                             for s, l in splits for i in (0, 1)), key=lambda x: x[0])
            print(f"  NAO: o melhor ramo (suporte {l or 'sem valor'}) erra {e} sequencia(s): "
                  + ", ".join(sorted(bad)))
    refs = every - A - B
    if refs:
        mono = [l for s, l in splits if s == A | B or s == refs]
        print("  Todas as de Lutacidiplasmatales juntas, sem referencia no meio: "
              + (f"sim ({mono[0]})" if mono else "nao"))
        print("Referencia mais proxima de cada sequencia (distancia na arvore):")
        for k in sorted(A | B):
            r = min(refs, key=lambda x: dist[k, x])
            print(f"  {k:42s} {r:46s}{dist[k, r]:.2f}  {Q[k]['env']}"
                  + (" | dsrB" if Q[k]["dsr"] else ""))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=f"{HD}/UBA184")
    ap.add_argument("--types",
                    default=f"{HD}/arqueias_extremofilas/01_sem_nome/type_candidates.tsv")
    ap.add_argument("--kofam", default="~/db/kofam")
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    sys.setrecursionlimit(10000)
    base, pil, out = a.base, f"{a.base}/03_piloto_marcadores", f"{a.base}/06_tipos_apra"
    M, hits = table(f"{pil}/markers_by_genome.tsv"), table(f"{pil}/marker_hits.tsv")
    types = [r for r in table(a.types) if r["order"] == "Lutacidiplasmatales"]
    G = {r["accession"]: r["species"] for r in M}
    proj = {r["accession"]: r["bioproject"] for r in M}
    env = {}
    for s in set(G.values()):
        env[s] = Counter(r["environment"] for r in M if r["species"] == s
                         and r["environment"] != "not stated").most_common(1)
        env[s] = env[s][0][0] if env[s] else "not stated"
    hmmsearch = find_bin(["hmmsearch"])
    find_bin(["iqtree3", "iqtree2", "iqtree"])
    thr, profiles = thresholds(a.kofam)
    os.makedirs(out, exist_ok=True)

    bios = alternatives(f"{base}/00_censo/ar53_metadata.tsv.gz")
    cands = [(r["species"], re.sub(r"^(GB|RS)_", "", r["best_genome"]), "tipo") for r in types]
    cands += [(G.get(x, "").replace("s__", ""), x, "alternativa") for x in ALT_ACC]
    R = reads(cands, bios, f"{base}/01_genomas_hq", proj, out)

    faa = f"{out}/all_hq.faa"
    if ok(f"{pil}/all_hq.faa"):
        faa = f"{pil}/all_hq.faa"
    elif not ok(faa):
        with open(faa + ".part", "w") as w:
            for g in G:
                for k, s in fasta(f"{base}/02_proteinas/{g}.faa").items():
                    w.write(f">{g}|{k}\n{s}\n")
        os.replace(faa + ".part", faa)
    state, _ = absences(G, faa, thr, profiles, out, hmmsearch, a.cpu)

    print("\n[4/4] Arvore de AprA")
    dsr = {G[r["accession"]] for r in hits if r["marker"] == "dsrB"}
    Q = pick_apra(G, env, hits, faa, dsr)
    refs = reference_proteomes(f"{out}/refs")
    ing = {x.replace(".", "_") for x in G}
    outg = [x for x in sorted(glob.glob(f"{base}/04_arvore/faa/*.faa"))
            if os.path.basename(x)[:-4] not in ing]
    X = ref_apra(refs, outg, profiles, thr, f"{out}/refs_hmm", hmmsearch, a.cpu)
    print(f"  Lutacidiplasmatales: {len(Q)} | referencias com aprA: {len(X)} "
          f"({', '.join(f'{k} {v}' for k, v in Counter(re.match('SRA_cren|SOB_II|SOB_I|[A-Za-z]+', x).group() for x in X).items())})")
    write(f"{out}/apra_tips.tsv", ["tip", "protein", "type", "environment", "dsrB", "length"],
          [[k, v["protein"], v["type"], v["env"], int(v["dsr"]), len(v["seq"])]
           for k, v in Q.items()])
    seqs = {**{k: v["seq"] for k, v in Q.items()}, **X}
    short = [k for k, s in seqs.items() if len(s) < 300]
    if short:
        print("  retiradas por serem curtas (< 300 aa):", ", ".join(short))
    seqs = {k: s for k, s in seqs.items() if k not in short}
    if ok(f"{out}/apra.treefile") and ok(f"{out}/apra.faa") and fasta(f"{out}/apra.faa") == seqs:
        print("  usando a arvore ja calculada")
    else:
        align_tree(seqs, out, a.cpu)

    print("\n=== RESUMO ===")
    for role in ("tipo", "alternativa"):
        c = Counter(r[3] for r in R if r[2] == role)
        print(f"Leituras brutas ({role}): " + " | ".join(f"{k} {v}" for k, v in c.most_common()))
    for st in ("SO NO PROJETO", "NAO ACHEI", "NAO CONFERIDO"):
        L = [f"{r[1]} ({r[0]})" for r in R if r[3] == st]
        if L:
            print(f"  {st}: " + "; ".join(L))
    print("\nAusencias (genomas; especies):")
    for m in ("aprA", "dsrAB"):
        c = Counter(state[g, m] for g in G)
        sp = defaultdict(set)
        for g, s in G.items():
            sp[s].add(state[g, m])
        f = Counter("presente" if "presente" in v else "duvidoso" if "duvidoso" in v
                    else "ausente" for v in sp.values())
        print(f"  {m:6s}" + " | ".join(f"{k} {c[k]}; {f[k]}"
                                       for k in ("presente", "duvidoso", "ausente")))
        L = sorted(s.replace("s__", "") for s, v in sp.items()
                   if "duvidoso" in v and "presente" not in v)
        if L:
            print("    especies duvidosas: " + ", ".join(L))
    analyse_tree(f"{out}/apra.treefile", Q)
    print("\nArquivos em:", out)
    print("=== TERMINADO: tipos_e_apra_uba184.py ===")


if __name__ == "__main__":
    main()
