#!/usr/bin/env python3
"""Os genes de metal estao em ilhas genomicas? Quatro sinais, com controles.

Para cada copia de um gene-alvo mede:
  [1] posicao no contig e distancia da borda (um gene na borda nao diz nada);
  [2] GC do gene e da janela de 10 genes, contra a distribuicao do proprio genoma;
  [3] genes de mobilidade (transposase, integrase, fago) a ate 5 genes de distancia;
  [4] conservacao da vizinhanca entre generos (gene antigo mantem os vizinhos).
Compara os genes de metal com os de acidez/enxofre e com proteinas ribossomais,
que sao o controle de heranca vertical. Usa o que o genomica_uba184.py deixou no HD.

Uso:
    python3 ~/Downloads/ilhas_uba184.py --cpu 4
"""
import argparse
import csv
import glob
import gzip
import os
import re
import statistics as st
import sys
import zipfile
from collections import Counter, defaultdict

HD = os.environ.get("UBA184_DATA", "data/UBA184")
# Alvos e controles. O veredito compara os tres grupos entre si.
SETS = {
    "metal": {"K03325": "acr3", "K00520": "merA", "K01551": "arsA", "K03741": "arsC",
              "K07755": "arsM", "K17686": "copA"},
    "acidez/enxofre": {"K01535": "H-ATPase", "K17218": "sqr", "K28385": "shdrA",
                       "K28386": "shdrB", "K28387": "shdrC", "K01698": "hemB",
                       "K01749": "hemC", "K01719": "hemD", "K03782": "katG"},
    "controle (ribossomo)": {"K02890": "rpl22", "K02933": "rpl6", "K02956": "rps15",
                             "K02982": "rps3", "K02988": "rps5", "K03231": "ef1a"},
}
MOBILE = re.compile(r"transposase|integrase|recombinase|phage|conjugat|relaxase|"
                    r"transposon|\bIS\d+ family", re.I)
NOT_MOBILE = re.compile(r"iron-sulfur|cluster insertion", re.I)
WIN, NEAR, EDGE = 5, 5, 3      # janela, raio de mobilidade, borda minima (em genes)


def ok(p):
    return os.path.exists(p) and os.path.getsize(p) > 0


def gc(s):
    g = s.count("G") + s.count("C") + s.count("g") + s.count("c")
    a = s.count("A") + s.count("T") + s.count("a") + s.count("t")
    return 100.0 * g / (g + a) if g + a else None


def contigs(path):
    out, k, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if k:
                    out[k] = "".join(buf)
                k, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if k:
        out[k] = "".join(buf)
    return out


def genes_of(path):
    """[(proteina, contig, inicio, fim)] na ordem do arquivo."""
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            p = line[1:].split()
            name = p[0]
            try:
                out.append((name, name.rsplit("_", 1)[0], int(p[2]), int(p[4])))
            except (IndexError, ValueError):
                continue
    return out


def load_kos(base):
    """{(genoma, proteina): ko} com o melhor escore relativo, e {ko: definicao}."""
    best, names = {}, {}
    f = f"{base}/08_genomica/ko_names.tsv"
    if ok(f):
        with open(f, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                names[r["ko"]] = r["definition"]
    h = f"{base}/08_genomica/ko_hits.tsv.gz"
    if not ok(h):
        sys.exit(f"ERRO: nao achei {h}. Rode antes o genomica_uba184.py.")
    with gzip.open(h, "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = (r["genome"], r["protein"])
            v = float(r["ratio"])
            if v > best.get(k, (0, ""))[0]:
                best[k] = (v, r["ko"])
    return {k: v[1] for k, v in best.items()}, names


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=HD)
    ap.add_argument("--cpu", type=int, default=4)      # aceito, nao usado
    a = ap.parse_args()
    base = os.path.expanduser(a.base)
    out = f"{base}/12_ilhas"
    feat = f"{base}/08_genomica/genome_features.tsv"
    if not ok(feat):
        sys.exit(f"ERRO: nao achei {feat} (o HD esta montado?)")
    with open(feat, encoding="utf-8") as fh:
        G = {r["genome"]: r for r in csv.DictReader(fh, delimiter="\t")}
    KO, NAMES = load_kos(base)
    mob = {k for k, d in NAMES.items() if MOBILE.search(d) and not NOT_MOBILE.search(d)}
    os.makedirs(out, exist_ok=True)
    want = {k: (grp, nm) for grp, d in SETS.items() for k, nm in d.items()}
    print(f"{len(G)} genomas; {len(mob)} KOs de mobilidade; {len(want)} genes-alvo",
          flush=True)

    rows, hood = [], defaultdict(list)
    for n, (g, r) in enumerate(sorted(G.items()), 1):
        acc = r["accession"]
        acc = acc.split("_", 1)[1] if acc[:3] in ("GB_", "RS_") else acc
        fna, faa = f"{base}/01_genomas_hq/{acc}.fna", f"{base}/02_proteinas/{acc}.faa"
        if not (ok(fna) and ok(faa)):
            continue
        C = contigs(fna)
        order, pos = defaultdict(list), {}
        for p, ctg, s, e in genes_of(faa):
            pos[p] = (ctg, s, e)
            order[ctg].append(p)
        # GC de cada CDS, para a distribuicao do genoma
        cds_gc = {}
        for p, (ctg, s, e) in pos.items():
            seq = C.get(ctg, "")[min(s, e) - 1:max(s, e)]
            v = gc(seq)
            if v is not None and len(seq) >= 150:
                cds_gc[p] = v
        if len(cds_gc) < 100:
            continue
        vals = list(cds_gc.values())
        mu, sd = st.mean(vals), st.pstdev(vals) or 1e-9
        for p, ko in ((p, KO.get((g, p))) for p in pos):
            if ko not in want:
                continue
            grp, nm = want[ko]
            ctg, s, e = pos[p]
            idx = order[ctg].index(p)
            L = len(order[ctg])
            edge = min(idx, L - 1 - idx)
            lo, hi = max(0, idx - WIN), min(L, idx + WIN + 1)
            w = [x for x in order[ctg][lo:hi] if x in cds_gc]
            wgc = st.mean(cds_gc[x] for x in w) if w else None
            near = [order[ctg][j] for j in range(max(0, idx - NEAR), min(L, idx + NEAR + 1))
                    if j != idx]
            nearko = [KO.get((g, x)) for x in near]
            rows.append(dict(
                group=grp, gene=nm, ko=ko, genome=g, genus=r["genus"].replace("g__", ""),
                species=r["species"], environment=r["environment"], protein=p, contig=ctg,
                contig_genes=L, gene_index=idx, genes_to_edge=edge,
                bp_to_edge=min(min(s, e) - 1, len(C.get(ctg, "")) - max(s, e)),
                gene_gc=round(cds_gc.get(p, float("nan")), 2), genome_gc=round(mu, 2),
                gene_gc_z=round((cds_gc[p] - mu) / sd, 2) if p in cds_gc else None,
                window_gc_z=round((wgc - mu) / sd, 2) if wgc is not None else None,
                mobility_genes=sum(k in mob for k in nearko),
                unannotated_near=sum(k is None for k in nearko), neighbours=len(near),
                neighbour_kos=";".join(k or "-" for k in nearko)))
            hood[(ko, r["genus"].replace("g__", ""), g)] = [k for k in nearko if k]
        if n % 25 == 0 or n == len(G):
            print(f"  {n}/{len(G)}", flush=True)

    if not rows:
        sys.exit("ERRO: nenhum gene-alvo localizado; confira 02_proteinas e 08_genomica.")
    cols = list(rows[0])
    with open(f"{out}/island_signals.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    # Conservacao da vizinhanca: Jaccard entre pares de generos diferentes
    def jac(a_, b_):
        A, B = set(a_), set(b_)
        return len(A & B) / len(A | B) if A | B else 0.0
    cons = {}
    for ko in {r["ko"] for r in rows}:
        H = {k: v for k, v in hood.items() if k[0] == ko and v}
        same = [jac(x, y) for (k1, g1, a1), x in H.items() for (k2, g2, a2), y in H.items()
                if a1 < a2 and g1 == g2]
        diff = [jac(x, y) for (k1, g1, a1), x in H.items() for (k2, g2, a2), y in H.items()
                if a1 < a2 and g1 != g2]
        cons[ko] = (st.median(same) if same else None, st.median(diff) if diff else None,
                    len(diff))
    with open(f"{out}/neighbourhood_conservation.tsv", "w", encoding="utf-8") as fh:
        fh.write("ko\tgene\tgroup\tmedian_jaccard_same_genus\tmedian_jaccard_between_genera"
                 "\tpairs_between_genera\n")
        for ko, (s_, d_, nd) in sorted(cons.items(), key=lambda i: want[i[0]][0]):
            fh.write(f"{ko}\t{want[ko][1]}\t{want[ko][0]}\t"
                     f"{'' if s_ is None else round(s_, 3)}\t"
                     f"{'' if d_ is None else round(d_, 3)}\t{nd}\n")

    z = f"{out}/ilhas_uba184.zip"
    with zipfile.ZipFile(z + ".part", "w", zipfile.ZIP_DEFLATED) as zf:
        zf.write(f"{out}/island_signals.tsv", "island_signals.tsv")
        zf.write(f"{out}/neighbourhood_conservation.tsv", "neighbourhood_conservation.tsv")
    os.replace(z + ".part", z)

    print("\n=== RESUMO ===")
    inner = [r for r in rows if r["genes_to_edge"] >= EDGE]
    print(f"Copias localizadas: {len(rows)}; longe da borda do contig (>= {EDGE} genes): "
          f"{len(inner)}")
    print("\nPOR GENE (so copias longe da borda)")
    print(f"{'grupo':22s}{'gene':10s}{'n':>4s}{'GC dif (pp)':>12s}{'GC z medio':>11s}"
          f"{'|z|>2':>7s}{'janela |z|>2':>13s}{'com mobilidade':>15s}{'sem anotacao':>13s}")
    for grp in SETS:
        for ko, nm in SETS[grp].items():
            v = [r for r in inner if r["ko"] == ko]
            if not v:
                print(f"{grp:22s}{nm:10s}{0:4d}{'ausente':>11s}")
                continue
            zs = [r["gene_gc_z"] for r in v if r["gene_gc_z"] is not None]
            wz = [r["window_gc_z"] for r in v if r["window_gc_z"] is not None]
            un = st.mean(r["unannotated_near"] / max(r["neighbours"], 1) for r in v)
            dif = st.mean(r["gene_gc"] - r["genome_gc"] for r in v)
            print(f"{grp:22s}{nm:10s}{len(v):4d}{dif:12.1f}{st.mean(zs):11.2f}"
                  f"{sum(abs(x) > 2 for x in zs):7d}{sum(abs(x) > 2 for x in wz):13d}"
                  f"{sum(r['mobility_genes'] > 0 for r in v):15d}{100 * un:12.0f}%")
    print("\nPOR GRUPO (media das copias)")
    for grp in SETS:
        v = [r for r in inner if r["group"] == grp]
        if not v:
            continue
        zs = [abs(r["gene_gc_z"]) for r in v if r["gene_gc_z"] is not None]
        print(f"  {grp:22s} n={len(v):4d}  |GC z| mediano {st.median(zs):.2f}; "
              f"copias com mobilidade perto {100 * sum(r['mobility_genes'] > 0 for r in v) / len(v):.0f}%; "
              f"vizinhos sem anotacao "
              f"{100 * st.mean(r['unannotated_near'] / max(r['neighbours'], 1) for r in v):.0f}%")
    print("\nCONSERVACAO DA VIZINHANCA (Jaccard dos KOs vizinhos; alto = vizinhos mantidos)")
    print(f"{'grupo':22s}{'gene':10s}{'mesmo genero':>14s}{'entre generos':>15s}{'pares':>7s}")
    for grp in SETS:
        for ko, nm in SETS[grp].items():
            if ko not in cons:
                continue
            s_, d_, nd = cons[ko]
            print(f"{grp:22s}{nm:10s}"
                  f"{'-' if s_ is None else f'{s_:.2f}':>14s}"
                  f"{'-' if d_ is None else f'{d_:.2f}':>15s}{nd:7d}")
    print("\nCOMO LER")
    print("  Ilha genomica: GC fora do genoma (|z| > 2), gene de mobilidade perto,")
    print("  vizinhanca pouco anotada e vizinhos que nao se mantem entre generos.")
    print("  Se os genes de metal nao se separarem do controle ribossomal, nao ha ilha.")
    print("  AVISO: estes sao MAGs. Ilhas com composicao atipica podem ter sido perdidas")
    print("  no binning, entao a ausencia de sinal nao prova ausencia de ilha.")
    print(f"\nMande este arquivo ({os.path.getsize(z) / 1e6:.1f} MB):\n  {z}")
    print("=== TERMINADO: ilhas_uba184.py ===")


if __name__ == "__main__":
    main()
