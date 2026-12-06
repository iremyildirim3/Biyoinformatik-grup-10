#!/usr/bin/env python3
"""
Üye B – Kural tabanlı CpG adası taraması (Eylem Alkın)

Amaç : 200 bp pencere / 50 bp adım ile GC% ve CpG o/e hesapla;
       GC > %50 ve o/e > 0,6 olan pencereleri aday işaretle;
       örtüşen/ardışık adayları birleştir; uzunluğu ≥ 200 bp olanları BED olarak yaz.
Girdi: data/islenmis/chr21_bolge2_UyeB.fa.gz          (bölge dizisi, büyük harf)
       data/islenmis/chr21_cpgIslands_bolge2_UyeB.bed (UCSC adaları, 4 sütun)
       data/ham/chr21.fa.gz                           (isteğe bağlı; küçük harfler = tekrarlar)
Çıktı: results/uyeB/ altında BED, CSV, iki şekil, ozet.json, ucsc_karsilastirma.json,
       pencere_istatistik.csv, yazilim_surumleri.json

Çalıştırma (depo kök klasöründen):
    python betikler/kural_tabanli_tarama_uyeB.py
"""

import argparse
import gzip
import json
import os
import platform
import shutil
import subprocess
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# Türkçe karakterleri (ı, ğ, ş, İ) doğru gösteren yazı tipi
plt.rcParams["font.family"] = "DejaVu Sans"


def parse_args():
    p = argparse.ArgumentParser(description="Kural tabanlı CpG adası taraması")
    p.add_argument("--fasta", default="data/islenmis/chr21_bolge2_UyeB.fa.gz")
    p.add_argument("--offset", type=int, default=14578925,
                   help="Bölgenin genomik başlangıç koordinatı (0 tabanlı)")
    p.add_argument("--bolge", default="bolge2", help="Dosya ve ada adlarında kullanılan bölge adı")
    p.add_argument("--win", type=int, default=200)
    p.add_argument("--step", type=int, default=50)
    p.add_argument("--gc", type=float, default=50.0)
    p.add_argument("--oe", type=float, default=0.6)
    p.add_argument("--min-len", type=int, default=200)
    p.add_argument("--outdir", default="results/uyeB")
    p.add_argument("--ucsc-bed", default="data/islenmis/chr21_cpgIslands_bolge2_UyeB.bed")
    p.add_argument("--ham-fasta", default="data/ham/chr21.fa.gz",
                   help="Tekrar oranı için soft-mask'li ham kromozom dizisi (yoksa atlanır)")
    return p.parse_args()


def read_fasta(path):
    """Tek kayıtlı FASTA okur (gzip'li ya da düz). Biopython gerektirmez."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return "".join(line.strip() for line in fh if not line.startswith(">"))


def count_cpg(s):
    return sum(1 for i in range(len(s) - 1) if s[i] == "C" and s[i + 1] == "G")


def sliding_windows(seq, win, step, gc_th, oe_th):
    rows = []
    for start in range(0, len(seq) - win + 1, step):
        w = seq[start : start + win]
        if "N" in w:
            continue
        nc = w.count("C")
        ng = w.count("G")
        ncg = count_cpg(w)
        gc = 100.0 * (nc + ng) / win
        oe = (ncg * win) / (nc * ng) if nc > 0 and ng > 0 else 0.0
        rows.append({
            "local_start": start,
            "local_end": start + win,
            "gc": gc,
            "oe": oe,
            "cpg": ncg,
            "candidate": (gc > gc_th) and (oe > oe_th),
        })
    return pd.DataFrame(rows)


def merge_candidates(df):
    cands = df[df["candidate"]].reset_index(drop=True)
    if cands.empty:
        return []
    islands = []
    cs = int(cands.loc[0, "local_start"])
    ce = int(cands.loc[0, "local_end"])
    for i in range(1, len(cands)):
        s = int(cands.loc[i, "local_start"])
        e = int(cands.loc[i, "local_end"])
        if s <= ce:
            ce = max(ce, e)
        else:
            islands.append((cs, ce))
            cs, ce = s, e
    islands.append((cs, ce))
    return islands


def island_stats(seq, islands, offset, min_len, bolge):
    recs = []
    for s, e in islands:
        if e - s < min_len:
            continue
        sub = seq[s:e]
        nc = sub.count("C")
        ng = sub.count("G")
        ncg = count_cpg(sub)
        L = e - s
        gc = 100.0 * (nc + ng) / L
        oe = (ncg * L) / (nc * ng) if nc > 0 and ng > 0 else 0.0
        recs.append({
            "chrom": "chr21",
            "start": offset + s,
            "end": offset + e,
            "name": f"rule_CpG:{ncg}_{bolge}",
            "score": int(round(min(oe, 2.0) * 500)),  # o/e × 500, en fazla 1000
            "length": L,
            "gc": round(gc, 2),
            "oe": round(oe, 3),
            "cpg": ncg,
        })
    return pd.DataFrame(recs)


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


def compare_ucsc(df_isl, ucsc):
    """bedtools intersect/jaccard'ın yaptığını basit Python ile hesaplar."""
    rule = list(zip(df_isl["start"], df_isl["end"]))
    uc = list(zip(ucsc["start"], ucsc["end"]))
    ucsc_yakalanan = sum(1 for u in uc if any(overlap(*u, *r) for r in rule))
    kural_ortusen = sum(1 for r in rule if any(overlap(*u, *r) for u in uc))
    kesisim = sum(overlap(*u, *r) for u in uc for r in rule)
    kural_bp = int(sum(e - s for s, e in rule))
    ucsc_bp = int(sum(e - s for s, e in uc))
    return {
        "ucsc_ada": len(uc),
        "kural_ada": len(rule),
        "ucsc_yakalanan_ada": ucsc_yakalanan,
        "ucsc_ile_ortusen_kural_adasi": kural_ortusen,
        "kesisim_bp": int(kesisim),
        "kural_bp": kural_bp,
        "ucsc_bp": ucsc_bp,
        "baz_duyarlilik": round(kesisim / ucsc_bp, 4) if ucsc_bp else None,
        "baz_kesinlik": round(kesisim / kural_bp, 4) if kural_bp else None,
        "jaccard": round(kesisim / (kural_bp + ucsc_bp - kesisim), 4) if kural_bp + ucsc_bp else None,
    }


def repeat_share(ham_path, df_isl, offset, region_len):
    """Ham dizide küçük harfler RepeatMasker/TRF tekrarlarıdır."""
    chrom = read_fasta(ham_path)
    region = chrom[offset : offset + region_len]
    adalar = [chrom[s:e] for s, e in zip(df_isl["start"], df_isl["end"])]
    kucuk = [sum(c.islower() for c in a) for a in adalar]
    toplam = sum(len(a) for a in adalar)
    return {
        "bolgede_tekrar_orani": round(sum(c.islower() for c in region) / len(region), 4),
        "ada_bazlarinda_tekrar_orani": round(sum(kucuk) / toplam, 4) if toplam else None,
        "cogunlugu_tekrar_olan_ada": int(sum(k > len(a) / 2 for k, a in zip(kucuk, adalar))),
    }


def plot_around_ucsc(df_win, df_isl, ucsc, offset, outpath, bolge_etiket):
    n = min(4, len(ucsc))
    if n == 0:
        return
    fig, axes = plt.subplots(n, 1, figsize=(11, 2.6 * n), squeeze=False)
    for idx in range(n):
        isl = ucsc.iloc[idx]
        ax = axes[idx, 0]
        mid = (isl["start"] + isl["end"]) // 2
        loc = mid - offset
        left = max(0, loc - 2500)
        right = min(df_win["local_end"].max(), loc + 2500)
        mask = (df_win["local_start"] >= left) & (df_win["local_end"] <= right)
        sub = df_win[mask]
        x = (sub["local_start"] + offset) / 1e6  # Mb
        ax.plot(x, sub["gc"], "b-", lw=1)
        ax.axhline(50, color="b", ls=":", alpha=0.5)
        ax2 = ax.twinx()
        ax2.plot(x, sub["oe"], color="darkorange", lw=1)
        ax2.axhline(0.6, color="darkorange", ls=":", alpha=0.5)
        ax.axvspan(isl["start"] / 1e6, isl["end"] / 1e6, color="green", alpha=0.25)
        for _, r in df_isl.iterrows():
            if r["start"] < isl["end"] + 1500 and r["end"] > isl["start"] - 1500:
                ax.axvspan(r["start"] / 1e6, r["end"] / 1e6, color="red", alpha=0.15)
        ax.set_ylabel("GC %", color="b")
        ax2.set_ylabel("CpG o/e", color="darkorange")
        ax.ticklabel_format(axis="x", useOffset=False, style="plain")
        ax.set_title(f"{isl['name']}  [{isl['start']:,}–{isl['end']:,}]  uzunluk = {isl['end'] - isl['start']} bp")
        if idx == n - 1:
            ax.set_xlabel("chr21 konumu (Mb)")
    handles = [plt.Line2D([], [], color="b", lw=1, label="GC %"),
               plt.Line2D([], [], color="darkorange", lw=1, label="CpG o/e"),
               Patch(color="green", alpha=0.25, label="UCSC adası"),
               Patch(color="red", alpha=0.15, label="Kural tabanlı ada")]
    fig.legend(handles=handles, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), frameon=False)
    fig.suptitle(f"{bolge_etiket} · Kayan pencere (200 bp / 50 bp) – UCSC adalarının çevresi", y=1.03)
    plt.tight_layout()
    plt.savefig(outpath, dpi=120, bbox_inches="tight")
    plt.close()


def versions():
    v = {"python": platform.python_version(), "numpy": np.__version__,
         "pandas": pd.__version__, "matplotlib": matplotlib.__version__}
    if shutil.which("bedtools"):
        out = subprocess.run(["bedtools", "--version"], capture_output=True, text=True).stdout
        v["bedtools"] = out.strip().split()[-1].lstrip("v")
    return v


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    bolge_etiket = args.bolge.replace("bolge", "Bölge ")

    seq = read_fasta(args.fasta).upper()
    print(f"Dizi uzunluğu: {len(seq)}")

    df_win = sliding_windows(seq, args.win, args.step, args.gc, args.oe)
    print(f"Pencere: {len(df_win)}, aday: {df_win['candidate'].sum()}")
    df_win[["gc", "oe"]].describe().to_csv(os.path.join(args.outdir, "pencere_istatistik.csv"))

    islands = merge_candidates(df_win)
    df_isl = island_stats(seq, islands, args.offset, args.min_len, args.bolge)
    print(f"Birleşik ada: {len(islands)}, ≥{args.min_len} bp: {len(df_isl)}")

    base = f"kural_adalari_{args.bolge}"
    bed_path = os.path.join(args.outdir, base + ".bed")
    with open(bed_path, "w") as f:
        for _, r in df_isl.iterrows():
            f.write(f"{r['chrom']}\t{int(r['start'])}\t{int(r['end'])}\t{r['name']}\t{int(r['score'])}\n")
    df_isl.to_csv(os.path.join(args.outdir, base + ".csv"), index=False)
    print(f"BED yazıldı: {bed_path}")

    karsilastirma = None
    if os.path.exists(args.ucsc_bed):
        ucsc = pd.read_csv(args.ucsc_bed, sep="\t", header=None, usecols=[0, 1, 2, 3],
                           names=["chrom", "start", "end", "name"])
        plot_around_ucsc(df_win, df_isl, ucsc, args.offset,
                         os.path.join(args.outdir, "sekil_kayan_pencere_ucsc_cevresi.png"), bolge_etiket)
        karsilastirma = compare_ucsc(df_isl, ucsc)
        if os.path.exists(args.ham_fasta):
            karsilastirma.update(repeat_share(args.ham_fasta, df_isl, args.offset, len(seq)))
        else:
            print(f"Uyarı: {args.ham_fasta} yok; tekrar oranı hesaplanmadı.")
        with open(os.path.join(args.outdir, "ucsc_karsilastirma.json"), "w") as f:
            json.dump(karsilastirma, f, indent=2, ensure_ascii=False)
        print(json.dumps(karsilastirma, indent=2, ensure_ascii=False))

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.hist(df_isl["length"], bins=25, color="steelblue", edgecolor="k", alpha=0.85)
    ax.axvline(df_isl["length"].median(), color="red", ls="--",
               label=f"Medyan = {df_isl['length'].median():.0f} bp")
    ax.set_xlabel("Ada uzunluğu (bp)")
    ax.set_ylabel("Ada sayısı")
    ax.set_title(f"Kural tabanlı adalar – uzunluk dağılımı ({bolge_etiket})")
    ax.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(args.outdir, "sekil_ada_uzunluk_dagilimi.png"), dpi=120)
    plt.close()

    summary = {
        "uye": "UyeB",
        "rol": "Kural tabanlı tarama",
        "bolge": f"{args.bolge}_UyeB",
        "koordinat": f"chr21:{args.offset}-{args.offset + len(seq)}",
        "dizi_uzunlugu": len(seq),
        "pencere": {"boyut": args.win, "adim": args.step},
        "esikler": {"GC_yuzde": args.gc, "oe": args.oe, "min_uzunluk": args.min_len},
        "sonuclar": {
            "pencere_sayisi": len(df_win),
            "aday_pencere": int(df_win["candidate"].sum()),
            "birlesik_ada": len(islands),
            "final_ada_ge200": len(df_isl),
            "ucsc_ada": karsilastirma["ucsc_ada"] if karsilastirma else None,
            "median_uzunluk": float(df_isl["length"].median()) if len(df_isl) else 0.0,
            "max_uzunluk": int(df_isl["length"].max()) if len(df_isl) else 0,
            "mean_gc": round(float(df_isl["gc"].mean()), 2) if len(df_isl) else None,
            "mean_oe": round(float(df_isl["oe"].mean()), 3) if len(df_isl) else None,
        },
        "tarih": datetime.now().strftime("%Y-%m-%d %H:%M"),
    }
    with open(os.path.join(args.outdir, "ozet.json"), "w") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    with open(os.path.join(args.outdir, "yazilim_surumleri.json"), "w") as f:
        json.dump(versions(), f, indent=2, ensure_ascii=False)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
