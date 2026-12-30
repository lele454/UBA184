#!/usr/bin/env python3
"""Ausencia real ou so escore abaixo do limiar? Confere os genes associados a mina.

[1] Refaz a busca dos genes associados sem limiar e guarda os 3 melhores escores por genoma.
[2] Extrai as sequencias dos melhores candidatos.
[3] Extrai a vizinhanca do gene pstB (6 genes de cada lado), onde as permeases PstC e PstA
    deveriam estar.
Usa os arquivos que o genomica_uba184.py ja deixou no HD. Nao baixa nada.

Uso:
    python3 ~/Downloads/confere_limiar_uba184.py --cpu 4
"""
import argparse
import os
import subprocess
import sys
import zipfile
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from genomica_uba184 import FOCUS, HD, fasta, find_bin, kofam, ok
except ImportError:
    sys.exit("ERRO: deixe este script na mesma pasta do genomica_uba184.py.")

KOS = """K00389 K00803 K01535 K01599 K01698 K01719 K01749 K01772 K02033 K02037 K02038 K02492
K02528 K03325 K03782 K04085 K04113 K06213 K06996 K07006 K07065 K07220 K08176 K08223 K09165
K09181 K09780 K12137 K12140 K12141 K13993 K15777 K17218 K23876 K24217 K28385 K28386 K28387
K00520 K01551 K02036 K02039 K02040""".split()
SEQ = set("""K01535 K02037 K02038 K03325 K08176 K17218 K28385 K28386 K28387 K02492 K01698 K01719
K01749 K01599 K01772 K03782 K00389 K08223""".split())
ANCHOR, FLANK = "K02036", 6


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=f"{HD}/UBA184")
    ap.add_argument("--kofam", default="~/db/kofam")
    ap.add_argument("--cpu", type=int, default=4)
    a = ap.parse_args()
    src, out = f"{a.base}/08_genomica", f"{a.base}/09_limiar"
    ufaa, umap, feat = (f"{src}/{x}" for x in ("unique.faa", "protein_map.tsv",
                                               "genome_features.tsv"))
    for p in (ufaa, umap, feat):
        if not ok(p):
            sys.exit(f"ERRO: nao achei {p}. O HD esta montado e o genomica_uba184.py terminou?")
    T, prof = kofam(a.kofam)
    kos = [k for k in KOS if k in T]
    if len(kos) < len(KOS):
        print("aviso: sem perfil ou limiar:", ", ".join(k for k in KOS if k not in T))
    if not kos:
        sys.exit("ERRO: nenhum dos genes tem perfil no KOfam.")
    hmmsearch = find_bin("hmmsearch")
    os.makedirs(f"{out}/tbl", exist_ok=True)
    with open(feat, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ig, igen = head.index("genome"), head.index("genus")
        genus = {}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            genus[c[ig]] = c[igen].replace("g__", "")
    copies, order, place = defaultdict(list), defaultdict(list), {}
    with open(umap) as fh:
        for line in fh:
            g, p, u = line.rstrip("\n").split("\t")
            copies[u].append((g, p))
            ctg = (g, p.rsplit("_", 1)[0])
            place[g, p] = (ctg, len(order[ctg]))
            order[ctg].append((p, u))

    print(f"[1/3] {len(kos)} genes sem limiar", flush=True)
    top, anchors = {}, set()
    for n, k in enumerate(kos, 1):
        tbl = f"{out}/tbl/{k}.tbl"
        if not ok(tbl):
            r = subprocess.run([hmmsearch, "--tblout", tbl + ".part", "-T", "5", "--noali",
                                "--cpu", str(a.cpu), "-o", os.devnull, f"{prof}/{k}.hmm", ufaa],
                               capture_output=True, text=True)
            if r.returncode:
                sys.exit(f"ERRO: hmmsearch falhou em {k}: {r.stderr.strip()[-400:]}")
            os.replace(tbl + ".part", tbl)
        thr, typ, _ = T[k]
        by = defaultdict(list)
        with open(tbl) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.split()
                s = float(c[8] if typ == "domain" else c[5])
                for g, p in copies[c[0]]:
                    by[g].append((s, p, c[0], float(c[4])))
                    if k == ANCHOR and s >= thr:
                        anchors.add((g, p))
        top[k] = {g: sorted(v, reverse=True)[:3] for g, v in by.items()}
        if n % 5 == 0 or n == len(kos):
            print(f"  {n}/{len(kos)}", flush=True)

    print("[2/3] Sequencias", flush=True)
    near, need = [], set()
    for g, p in sorted(anchors):
        ctg, i = place[g, p]
        for j in range(max(0, i - FLANK), min(len(order[ctg]), i + FLANK + 1)):
            q, u = order[ctg][j]
            near.append((g, p, j - i, q, u))
            need.add(u)
    for k in SEQ & set(top):
        need |= {v[0][2] for v in top[k].values() if v}
    seqs = {h: s for h, s in fasta(ufaa) if h in need}
    with open(f"{out}/scores.tsv", "w") as f:
        f.write("ko\tthreshold\tgenome\tgenus\trank\tprotein\tscore\tratio\tevalue\n")
        for k in kos:
            for g in sorted(genus):
                v = top[k].get(g) or [(0.0, "-", "-", 999.0)]
                for r, (s, p, _, e) in enumerate(v, 1):
                    f.write(f"{k}\t{T[k][0]}\t{g}\t{genus[g]}\t{r}\t{p}\t{s}"
                            f"\t{s / T[k][0]:.3f}\t{e}\n")
    with open(f"{out}/best_hits.faa", "w") as f:
        for k in sorted(SEQ & set(top)):
            for g in sorted(top[k]):
                s, p, u, _ = top[k][g][0]
                f.write(f">{k}|{g}|{p}|{genus.get(g, '-')}|{s}\n{seqs[u]}\n")

    print("[3/3] Vizinhanca de pstB", flush=True)
    with open(f"{out}/pst_neighborhood.tsv", "w") as f:
        f.write("genome\tgenus\tpstB\toffset\tprotein\tsequence\n")
        for g, p, d, q, u in near:
            f.write(f"{g}\t{genus.get(g, '-')}\t{p}\t{d}\t{q}\t{seqs[u]}\n")
    z = f"{out}/limiar_uba184.zip"
    with zipfile.ZipFile(z + ".part", "w", zipfile.ZIP_DEFLATED) as zf:
        for n in ("scores.tsv", "best_hits.faa", "pst_neighborhood.tsv"):
            zf.write(f"{out}/{n}", n)
    os.replace(z + ".part", z)

    print("\n=== RESUMO ===")
    print("Genomas por melhor escore: acima do limiar / entre 50 e 100% dele / abaixo de 50%")
    names = {v: k for k, v in FOCUS.items()}
    grp = {n: [g for g in genus if genus[g] == names[n]] for n in names}
    grp["Lutacidiplasma"] = [g for g in genus if genus[g] == "Lutacidiplasma"]
    cols = [c for c in grp if grp[c]]
    print("KO     " + " ".join(c[:12].rjust(12) for c in cols))
    for k in kos:
        cell = []
        for c in cols:
            r = [(top[k][g][0][0] if g in top[k] else 0) / T[k][0] for g in grp[c]]
            cell.append(f"{sum(x >= 1 for x in r)}/{sum(.5 <= x < 1 for x in r)}/"
                        f"{sum(x < .5 for x in r)}".rjust(12))
        print(k + " " + " ".join(cell))
    print(f"\nMande este arquivo ({os.path.getsize(z) / 1e6:.1f} MB):\n  {z}")
    print("=== TERMINADO: confere_limiar_uba184.py ===")


if __name__ == "__main__":
    main()
