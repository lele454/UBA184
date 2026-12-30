#!/usr/bin/env python3
"""Genomica comparativa da ordem Lutacidiplasmatales: dados para a comparacao mina x solo.

[1] Reune e deduplica as proteinas de todos os genomas HQ do censo.
[2] Procura todos os KOs procarioticos do KOfam (parte demorada; retomavel).
[3] Mede cada genoma: tamanho, GC, densidade codificante, aminoacidos.
[4] Extrai as sequencias dos genes de metal, para conferir os sitios cataliticos.
No fim gera um unico .zip para mandar ao Claude.

Uso:
    python3 ~/Downloads/genomica_uba184.py --cpu 4
"""
import argparse
import csv
import glob
import gzip
import hashlib
import os
import shutil
import statistics as st
import subprocess
import sys
import time
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

# UBA184_DATA aponta para a pasta UBA184; aqui HD e a pasta-mae dela
HD = os.path.dirname(os.environ.get("UBA184_DATA", "data/UBA184"))
AA = "ACDEFGHIKLMNPQRSTVWY"
METAL = {"K03325": "acr3", "K00520": "merA", "K01551": "arsA", "K03741": "arsC",
         "K07755": "arsM", "K17686": "copA"}
FOCUS = {"JAMCUS01": "Duriniplasma", "JAJYEA01": "Gimliplasma", "JAJZYH01": "Baliniplasma",
         "JAKAAX01": "Gloiniplasma", "JAKIWV01": "Elrondiplasma"}
CHUNK = 100


def ok(p):
    return os.path.exists(p) and os.path.getsize(p) > 0


def find_bin(n):
    hit = [shutil.which(n)] if shutil.which(n) else [
        h for b in ("~/anot", "~/micromamba/envs/*", "~/.local/share/mamba/envs/*",
                    "~/miniconda3/envs/*", "~/miniforge3/envs/*")
        for h in sorted(glob.glob(os.path.expanduser(f"{b}/bin/{n}")))]
    if not hit:
        sys.exit(f"ERRO: nao achei {n}.")
    return hit[0]


def fasta(p):
    """[(cabecalho, sequencia)]"""
    out, h, s = [], None, []
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                if h is not None:
                    out.append((h, "".join(s)))
                h, s = line[1:].rstrip(), []
            else:
                s.append(line.strip())
    if h is not None:
        out.append((h, "".join(s)))
    return out


def kofam(root):
    root = os.path.expanduser(root)
    for sub in ("", "*/"):
        ko, pr = glob.glob(f"{root}/{sub}ko_list"), glob.glob(f"{root}/{sub}profiles")
        if ko and pr:
            break
    else:
        sys.exit(f"ERRO: nao achei ko_list e profiles/ em {root}. Use --kofam.")
    T = {}
    with open(ko[0], encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            try:
                T[r["knum"]] = (float(r["threshold"]), r["score_type"], r["definition"])
            except ValueError:
                pass                        # KO sem limiar: nao da para decidir presenca
    hal = f"{pr[0]}/prokaryote.hal"
    if ok(hal):
        with open(hal) as fh:
            keep = {os.path.basename(x.strip())[:6] for x in fh if x.strip()}
        T = {k: v for k, v in T.items() if k in keep}
    else:
        print("  aviso: sem prokaryote.hal; uso todos os KOs (mais demorado)")
    T = {k: v for k, v in T.items() if ok(f"{pr[0]}/{k}.hmm")}
    if len(T) < 5:
        sys.exit("ERRO: quase nenhum perfil do KOfam encontrado em " + pr[0])
    return T, pr[0]


def collect(accs, pdir, out):
    """Proteinas identicas entram uma vez so; o mapa guarda todas as copias."""
    ufaa, umap = f"{out}/unique.faa", f"{out}/protein_map.tsv"
    sig, fsig = hashlib.md5("\n".join(accs).encode()).hexdigest(), f"{out}/unique.md5"
    if ok(ufaa) and ok(umap) and ok(fsig) and open(fsig).read() == sig:
        return ufaa, umap
    shutil.rmtree(f"{out}/chunks", ignore_errors=True)
    ids = {}
    with open(ufaa, "w") as f, open(umap, "w") as m:
        for a in accs:
            for h, s in fasta(f"{pdir}/{a}.faa"):
                s = s.replace("*", "")
                k = hashlib.md5(s.encode()).digest()
                if k not in ids:
                    ids[k] = f"u{len(ids)}"
                    f.write(f">{ids[k]}\n{s}\n")
                m.write(f"{a}\t{h.split()[0]}\t{ids[k]}\n")
    with open(fsig, "w") as fh:
        fh.write(sig)
    return ufaa, umap


def search(T, prof, faa, out, hmmsearch, cpu):
    cdir = f"{out}/chunks"
    os.makedirs(cdir, exist_ok=True)
    kos = sorted(T, key=lambda k: (T[k][0], k))  # limiares parecidos juntos
    parts = [kos[i:i + CHUNK] for i in range(0, len(kos), CHUNK)]

    def one(i):
        res = f"{cdir}/{i:04d}.tsv"
        if os.path.exists(res):
            return res, False
        hmm, tbl = f"{cdir}/{i:04d}.hmm", f"{cdir}/{i:04d}.tbl"
        with open(hmm, "wb") as w:
            for k in parts[i]:
                with open(f"{prof}/{k}.hmm", "rb") as fh:
                    shutil.copyfileobj(fh, w)
        low = max(1.0, .9 * T[parts[i][0]][0])
        r = subprocess.run([hmmsearch, "--tblout", tbl, "-T", f"{low:.1f}", "--cpu", "1",
                            "--noali", "-o", os.devnull, hmm, faa],
                           capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(f"hmmsearch falhou no bloco {i}: {r.stderr.strip()[-400:]}")
        with open(tbl) as fh, open(res + ".part", "w") as w:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.split()
                thr, typ, _ = T[c[2]]
                s = float(c[8] if typ == "domain" else c[5])
                if s >= thr:
                    w.write(f"{c[0]}\t{c[2]}\t{s}\t{s / thr if thr else 0:.3f}\n")
        os.replace(res + ".part", res)
        os.remove(hmm)
        os.remove(tbl)
        return res, True

    t0, new, files = time.time(), 0, []
    ex = ThreadPoolExecutor(cpu)
    try:
        jobs = [ex.submit(one, i) for i in range(len(parts))]
        for n, j in enumerate(as_completed(jobs), 1):
            f, fresh = j.result()
            files.append(f)
            new += fresh
            if fresh and (new % 5 == 0 or n == len(parts)):
                left = (time.time() - t0) / new * (len(parts) - n) / 60
                print(f"  {n}/{len(parts)} blocos; faltam cerca de {left:.0f} min", flush=True)
    except BaseException as e:
        ex.shutdown(wait=False, cancel_futures=True)
        if isinstance(e, RuntimeError):
            sys.exit("ERRO: " + str(e))
        raise
    ex.shutdown()
    return sorted(files)


def features(acc, gdir, pdir):
    c = [s.upper() for _, s in fasta(f"{gdir}/{acc}.fna")]
    size = sum(map(len, c))
    gc = sum(s.count("G") + s.count("C") for s in c)
    at = sum(s.count("A") + s.count("T") for s in c)
    half, n50 = 0, 0
    for x in sorted(map(len, c), reverse=True):
        half += x
        if half >= size / 2:
            n50 = x
            break
    P = fasta(f"{pdir}/{acc}.faa")
    cds = sum(abs(int(h.split(" # ")[2]) - int(h.split(" # ")[1])) + 1 for h, _ in P)
    aa = Counter()
    for _, s in P:
        aa.update(s)
    tot = sum(aa[x] for x in AA)
    return [size, len(c), n50, round(100 * gc / (gc + at), 3), len(P),
            round(cds / size, 4), st.median(len(s.rstrip("*")) for _, s in P)] \
        + [round(100 * aa[x] / tot, 4) for x in AA]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=f"{HD}/UBA184")
    ap.add_argument("--kofam", default="~/db/kofam")
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    base, out = a.base, f"{a.base}/08_genomica"
    gdir, pdir = f"{base}/01_genomas_hq", f"{base}/02_proteinas"
    tab = f"{base}/00_censo/uba184_genomes_env.tsv"
    if not ok(tab):
        sys.exit("ERRO: nao achei " + tab + " (o HD esta montado?)")
    with open(tab, encoding="utf-8", newline="") as fh:
        G = [r for r in csv.DictReader(fh, delimiter="\t") if r["quality"] == "HQ"]
    for r in G:
        r["acc"] = r["accession"].split("_", 1)[1] if r["accession"][:3] in ("GB_", "RS_") \
            else r["accession"]
    miss = [r["acc"] for r in G if not (ok(f"{gdir}/{r['acc']}.fna")
                                        and ok(f"{pdir}/{r['acc']}.faa"))]
    if miss:
        print(f"AVISO: {len(miss)} genomas sem .fna ou .faa ficam de fora:", ", ".join(miss[:5]))
    G = sorted((r for r in G if r["acc"] not in set(miss)), key=lambda r: r["acc"])
    if not G:
        sys.exit("ERRO: nenhum genoma com .fna e .faa em " + base)
    hmmsearch = find_bin("hmmsearch")
    T, prof = kofam(a.kofam)
    os.makedirs(out, exist_ok=True)

    print(f"[1/4] Proteinas de {len(G)} genomas HQ", flush=True)
    ufaa, umap = collect([r["acc"] for r in G], pdir, out)

    print(f"[2/4] {len(T)} KOs (pode interromper e rodar de novo)", flush=True)
    hits = defaultdict(list)
    for f in search(T, prof, ufaa, out, hmmsearch, a.cpu):
        with open(f) as fh:
            for line in fh:
                u, k, s, q = line.split()
                hits[u].append((k, s, q))
    need = {u for u in hits if any(k in METAL for k, _, _ in hits[u])}
    seqs = {h: s for h, s in fasta(ufaa) if h in need}
    genus = {r["acc"]: r["genus"].replace("g__", "") for r in G}
    kos, ann, nprot = defaultdict(set), Counter(), Counter()
    with open(umap) as m, gzip.open(f"{out}/ko_hits.tsv.gz", "wt") as w, \
            open(f"{out}/metal_proteins.faa", "w") as f:
        w.write("genome\tprotein\tko\tscore\tratio\n")
        for line in m:
            acc, p, u = line.rstrip("\n").split("\t")
            nprot[acc] += 1
            ann[acc] += u in hits
            for k, s, q in hits.get(u, ()):
                kos[acc].add(k)
                w.write(f"{acc}\t{p}\t{k}\t{s}\t{q}\n")
                if k in METAL:
                    f.write(f">{METAL[k]}|{acc}|{p}|{genus[acc]}|{s}\n{seqs[u]}\n")

    print("[3/4] Medidas de cada genoma", flush=True)
    F = {r["acc"]: features(r["acc"], gdir, pdir) for r in G}
    cols = ["size_bp", "contigs", "n50", "gc", "cds", "coding_density", "median_protein"]
    keep = [c for c in G[0] if c != "acc"]
    with open(f"{out}/genome_features.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome"] + keep + cols + ["annotated", "n_kos"] + ["aa_" + x for x in AA])
        for r in G:
            x = r["acc"]
            w.writerow([x] + [r[c] for c in keep] + F[x][:7] + [ann[x], len(kos[x])] + F[x][7:])
    seen = set().union(*kos.values()) if kos else set()
    with open(f"{out}/ko_names.tsv", "w", encoding="utf-8") as fh:
        fh.write("ko\tthreshold\tscore_type\tdefinition\n")
        for k in sorted(seen):
            fh.write(f"{k}\t{T[k][0]}\t{T[k][1]}\t{T[k][2]}\n")

    print("[4/4] Pacote", flush=True)
    z = f"{out}/genomica_uba184.zip"
    with zipfile.ZipFile(z + ".part", "w", zipfile.ZIP_DEFLATED) as zf:
        for n in ("ko_hits.tsv.gz", "genome_features.tsv", "ko_names.tsv", "metal_proteins.faa"):
            zf.write(f"{out}/{n}", n)
    os.replace(z + ".part", z)

    print("\n=== RESUMO ===")
    print(f"Genomas: {len(G)}; proteinas: {sum(nprot.values())}; KOs encontrados: {len(seen)}")
    print(f"{'genero':16s}{'n':>4s}{'Mb':>7s}{'GC%':>7s}{'dens.':>7s}{'KOs':>6s}{'anotado':>9s}")
    by = defaultdict(list)
    for x, g in genus.items():
        by[FOCUS.get(g, g)].append(x)
    for g in sorted(by, key=lambda g: (g not in FOCUS.values(), g)):
        v = by[g]
        md = lambda fn: st.median(fn(x) for x in v)
        print(f"{g:16s}{len(v):4d}{md(lambda x: F[x][0]) / 1e6:7.2f}{md(lambda x: F[x][3]):7.1f}"
              f"{md(lambda x: F[x][5]):7.3f}{md(lambda x: len(kos[x])):6.0f}"
              f"{100 * md(lambda x: ann[x] / nprot[x]):8.0f}%")
    print(f"\nMande este arquivo ({os.path.getsize(z) / 1e6:.1f} MB):\n  {z}")
    print("=== TERMINADO: genomica_uba184.py ===")


if __name__ == "__main__":
    main()
