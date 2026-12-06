#!/usr/bin/env python3
"""
Üye C – HMM parametre tahmini (denetimli) · Nida Koşmat

Amaç : UCSC adalarını doğru etiket kabul edip her bazı ADA (1) / ADA_DISI (0)
       olarak işaretlemek; sayımla başlangıç, geçiş ve yayılım (basit + dinükleotit)
       olasılıklarını tahmin etmek. Sıfır sayımlar için pseudocount eklenir.
Girdi: data/ham/chr21.fa.gz                     (tüm kromozom; N'ler sayılmaz)
       data/islenmis/chr21_cpgIslands.bed       (UCSC adaları, 446 ada)
       data/islenmis/chr21_bolgeler_5.bed       (yalnızca bölge karşılaştırması için)
Çıktı: results/uyeC/ altında sayım ve olasılık tabloları, hmm_parametreleri.json
       (Üye D'nin Viterbi girdisi), ozet.json, yazilim_surumleri.json

Çalıştırma (depo kök klasöründen):
    python scripts/hmm_parametre_tahmini_uyeC.py
"""

import argparse
import gzip
import json
import os
import platform
from datetime import datetime

import numpy as np
import pandas as pd

STATES = ["DISI", "ADA"]
BASES = "ACGT"


def parse_args():
    p = argparse.ArgumentParser(description="HMM parametre tahmini (Üye C)")
    p.add_argument("--fasta", default="data/ham/chr21.fa.gz")
    p.add_argument("--ucsc-bed", default="data/islenmis/chr21_cpgIslands.bed")
    p.add_argument("--bolgeler-bed", default="data/islenmis/chr21_bolgeler_5.bed",
                   help="Bölge karşılaştırması için (yoksa atlanır)")
    p.add_argument("--karsilastirma-bolgesi", default="bolge3_UyeC")
    p.add_argument("--pseudo", type=float, default=1.0, help="Pseudocount")
    p.add_argument("--outdir", default="results/uyeC")
    return p.parse_args()


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return "".join(line.strip() for line in fh if not line.startswith(">")).upper()


def encode(seq):
    """A,C,G,T → 0..3; N ve diğer harfler → 4 (sayıma katılmaz)."""
    a = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    code = np.full(len(a), 4, dtype=np.int8)
    for i, b in enumerate(BASES):
        code[a == ord(b)] = i
    return code


def count_params(code, labels):
    """Geçiş, basit yayılım ve dinükleotit yayılım sayımları; N içeren konumlar ve
    N'nin iki yanındaki geçişler dışlanır."""
    ok = code < 4
    pair = ok[:-1] & ok[1:]
    trans = np.zeros((2, 2))
    np.add.at(trans, (labels[:-1][pair], labels[1:][pair]), 1)
    emit = np.zeros((2, 4))
    np.add.at(emit, (labels[ok], code[ok]), 1)
    dinuc = np.zeros((2, 4, 4))
    np.add.at(dinuc, (labels[1:][pair], code[:-1][pair], code[1:][pair]), 1)
    start = np.array([np.sum(ok & (labels == 0)), np.sum(ok & (labels == 1))], dtype=float)
    return trans, emit, dinuc, start


def normalize(counts, pseudo, axis):
    c = counts + pseudo
    return c / c.sum(axis=axis, keepdims=True)


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    seq = read_fasta(args.fasta)
    L = len(seq)
    code = encode(seq)
    n_acgt = int(np.sum(code < 4))
    print(f"Dizi: {L:,} bp; A/C/G/T: {n_acgt:,}; N ve diğer: {L - n_acgt:,}")

    ucsc = pd.read_csv(args.ucsc_bed, sep="\t", header=None, usecols=[0, 1, 2, 3],
                       names=["chrom", "start", "end", "name"])
    labels = np.zeros(L, dtype=np.uint8)
    for s, e in zip(ucsc["start"], ucsc["end"]):
        labels[int(s):int(e)] = 1
    n_ada = int(np.sum(labels[code < 4]))
    print(f"UCSC ada: {len(ucsc)}, ADA baz: {n_ada:,} ({100 * n_ada / n_acgt:.3f}% / ACGT)")

    trans, emit, dinuc, start_c = count_params(code, labels)
    trans_p = normalize(trans, args.pseudo, 1)
    emit_p = normalize(emit, args.pseudo, 1)
    dinuc_p = normalize(dinuc, args.pseudo, 2)
    start_p = normalize(start_c, args.pseudo, 0)

    # --- CSV tabloları
    idx_from = ["from_DISI", "from_ADA"]
    cols_to = ["to_DISI", "to_ADA"]
    pd.DataFrame(trans, index=idx_from, columns=cols_to).to_csv(os.path.join(args.outdir, "gecis_sayimlari.csv"))
    pd.DataFrame(trans_p, index=idx_from, columns=cols_to).to_csv(os.path.join(args.outdir, "gecis_olasiliklari.csv"))
    pd.DataFrame(emit, index=STATES, columns=list(BASES)).to_csv(os.path.join(args.outdir, "emisyon_basit_sayim.csv"))
    pd.DataFrame(emit_p, index=STATES, columns=list(BASES)).to_csv(os.path.join(args.outdir, "emisyon_basit.csv"))
    rows = [{"state": STATES[s], "prev": pb, "curr": cb,
             "count": dinuc[s, pi, ci], "prob": dinuc_p[s, pi, ci]}
            for s in range(2) for pi, pb in enumerate(BASES) for ci, cb in enumerate(BASES)]
    pd.DataFrame(rows).to_csv(os.path.join(args.outdir, "emisyon_dinukleotit.csv"), index=False)

    def as_dict2(m):
        return {STATES[i]: {STATES[j]: float(m[i, j]) for j in range(2)} for i in range(2)}

    def as_emit(m):
        return {STATES[s]: {b: float(m[s, i]) for i, b in enumerate(BASES)} for s in range(2)}

    def as_dinuc(m):
        return {STATES[s]: {pb: {cb: float(m[s, pi, ci]) for ci, cb in enumerate(BASES)}
                            for pi, pb in enumerate(BASES)} for s in range(2)}

    pgc = {STATES[s]: float(dinuc_p[s, 1, 2]) for s in range(2)}
    gc = {STATES[s]: float(emit_p[s, 1] + emit_p[s, 2]) for s in range(2)}
    tarih = datetime.now().strftime("%Y-%m-%d %H:%M")

    params = {
        "uye": "Nida Koşmat (UyeC)",
        "kapsam": "tüm chr21 (hg38); N bazları ve N'ye komşu geçişler sayılmadı",
        "seq_len": L,
        "n_acgt": n_acgt,
        "pseudocount": args.pseudo,
        "n_ucsc_islands": len(ucsc),
        "n_ada_bases": n_ada,
        "n_disi_bases": n_acgt - n_ada,
        "states": STATES,
        "bases": list(BASES),
        "start_probs": {STATES[i]: float(start_p[i]) for i in range(2)},
        "transition_probs": as_dict2(trans_p),
        "transition_counts": as_dict2(trans),
        "emission_simple": as_emit(emit_p),
        "emission_simple_counts": as_emit(emit),
        "emission_dinucleotide": as_dinuc(dinuc_p),
        "P_G_given_C": pgc,
        "tarih": tarih,
        "not": ("Denetimli tahmin: UCSC adaları ADA, geri kalan ADA_DISI. Başlangıç olasılığı = "
                "ACGT bazları içinde durum oranı. Pseudocount tüm sayımlara eklendi. Dinükleotit "
                "yayılım P(baz_t | durum_t, baz_t-1) CpG sinyalini yakalar."),
    }
    with open(os.path.join(args.outdir, "hmm_parametreleri.json"), "w") as f:
        json.dump(params, f, indent=2, ensure_ascii=False)

    # --- Bölge karşılaştırması: parametreler tek bir bölgeden kestirilseydi ne olurdu?
    karsilastirma = None
    if os.path.exists(args.bolgeler_bed):
        reg = pd.read_csv(args.bolgeler_bed, sep="\t", header=None, usecols=[0, 1, 2, 3],
                          names=["chrom", "start", "end", "name"])
        r = reg[reg["name"] == args.karsilastirma_bolgesi]
        if len(r):
            s, e = int(r["start"].iloc[0]), int(r["end"].iloc[0])
            t2, e2, d2, _ = count_params(code[s:e], labels[s:e])
            tp2, ep2, dp2 = normalize(t2, args.pseudo, 1), normalize(e2, args.pseudo, 1), normalize(d2, args.pseudo, 2)
            karsilastirma = {
                "bolge": args.karsilastirma_bolgesi,
                "koordinat": f"chr21:{s}-{e}",
                "ada_sayisi": int(((ucsc["start"] >= s) & (ucsc["end"] <= e)).sum()),
                "DISI_to_ADA": {"bolge": float(tp2[0, 1]), "tum_kromozom": float(trans_p[0, 1])},
                "ADA_to_DISI": {"bolge": float(tp2[1, 0]), "tum_kromozom": float(trans_p[1, 0])},
                "P_G_given_C_DISI": {"bolge": float(dp2[0, 1, 2]), "tum_kromozom": pgc["DISI"]},
                "P_G_given_C_ADA": {"bolge": float(dp2[1, 1, 2]), "tum_kromozom": pgc["ADA"]},
                "GC_DISI": {"bolge": float(ep2[0, 1] + ep2[0, 2]), "tum_kromozom": gc["DISI"]},
                "GC_ADA": {"bolge": float(ep2[1, 1] + ep2[1, 2]), "tum_kromozom": gc["ADA"]},
            }
            with open(os.path.join(args.outdir, "bolge_karsilastirma.json"), "w") as f:
                json.dump(karsilastirma, f, indent=2, ensure_ascii=False)

    ozet = {
        "uye": "Nida Koşmat (UyeC)",
        "rol": "HMM parametreleri (geçiş + yayılım)",
        "kapsam": params["kapsam"],
        "n_ucsc_islands": len(ucsc),
        "n_ada_bases": n_ada,
        "ada_fraction_pct": round(100 * n_ada / n_acgt, 4),
        "pseudocount": args.pseudo,
        "start_probs": params["start_probs"],
        "transition_probs": params["transition_probs"],
        "emission_simple_GC": gc,
        "P_G_given_C": pgc,
        "tarih": tarih,
    }
    with open(os.path.join(args.outdir, "ozet.json"), "w") as f:
        json.dump(ozet, f, indent=2, ensure_ascii=False)
    with open(os.path.join(args.outdir, "yazilim_surumleri.json"), "w") as f:
        json.dump({"python": platform.python_version(), "numpy": np.__version__,
                   "pandas": pd.__version__}, f, indent=2)

    print(json.dumps(ozet, indent=2, ensure_ascii=False))
    if karsilastirma:
        print(json.dumps(karsilastirma, indent=2, ensure_ascii=False))
    print(f"Çıktılar: {args.outdir}/")


if __name__ == "__main__":
    main()
