#!/usr/bin/env python3
"""
Üye B – Kural tabanlı CpG adası taraması, tüm chr21 (Eylem Alkın)

Amaç : Kromozomun tamamında tek geçişte 200 bp pencere / 50 bp adım ile GC% ve
       CpG o/e hesaplamak; GC > %50 ve o/e > 0,6 olan pencereleri birleştirip
       ≥ 200 bp olanları ada olarak yazmak. Tarama iki kez yapılır:
         maskesiz : bütün bazlar (asıl sonuç, results/kural_tabanli_adalar.bed)
         maskeli  : tekrar bölgeleri (ham dizide küçük harf) N sayılır
Pencere ızgarası kromozomun 0. bazından başlar; bölge sınırlarına bağlı değildir.
Girdi: data/ham/chr21.fa.gz, data/islenmis/chr21_cpgIslands.bed
Çıktı: results/kural_tabanli_adalar.bed, results/uyeB/tum_chr21/ altında tablolar,
       UCSC karşılaştırması, filtre akış tablosu, özet, şekiller, yazılım sürümleri

Çalıştırma (depo kök klasöründen):
    python scripts/kural_tabanli_tarama_tum_uyeB.py
"""

import argparse
import gzip
import json
import os
import platform
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

plt.rcParams["font.family"] = "DejaVu Sans"  # Türkçe karakterler (ı, ğ, ş, İ)


def parse_args():
    p = argparse.ArgumentParser(description="Kural tabanlı CpG adası taraması (tüm chr21)")
    p.add_argument("--fasta", default="data/ham/chr21.fa.gz")
    p.add_argument("--ucsc-bed", default="data/islenmis/chr21_cpgIslands.bed")
    p.add_argument("--win", type=int, default=200)
    p.add_argument("--step", type=int, default=50)
    p.add_argument("--gc", type=float, default=50.0)
    p.add_argument("--oe", type=float, default=0.6)
    p.add_argument("--min-len", type=int, default=200)
    p.add_argument("--out-bed", default="results/kural_tabanli_adalar.bed")
    p.add_argument("--outdir", default="results/uyeB/tum_chr21")
    return p.parse_args()


def read_fasta_raw(path):
    """Harf büyüklüğü korunarak okur (küçük harf = tekrar)."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return "".join(line.strip() for line in fh if not line.startswith(">"))


def encode(raw, maskeli):
    """A,C,G,T → 0..3; N → 4. maskeli=True ise küçük harfler de 4 (N) olur."""
    a = np.frombuffer(raw.encode("ascii"), dtype=np.uint8)
    code = np.full(len(a), 4, dtype=np.int8)
    for i, (b, k) in enumerate(zip("ACGT", "acgt")):
        code[a == ord(b)] = i
        if not maskeli:
            code[a == ord(k)] = i
    return code


def kum(x):
    return np.concatenate(([0], np.cumsum(x, dtype=np.int64)))


def tara(code, win, step, gc_th, oe_th, min_len):
    """Kayan pencere + aday işaretleme + birleştirme + uzunluk filtresi (döngüsüz pencere hesabı)."""
    n = len(code)
    kC, kG, kN = kum(code == 1), kum(code == 2), kum(code == 4)
    kCG = kum((code[:-1] == 1) & (code[1:] == 2))
    bas = np.arange(0, n - win + 1, step, dtype=np.int64)
    son = bas + win
    nC, nG, nN = kC[son] - kC[bas], kG[son] - kG[bas], kN[son] - kN[bas]
    nCG = kCG[son - 1] - kCG[bas]  # iki bazı da pencere içinde olan CG'ler
    temiz = nN == 0
    with np.errstate(divide="ignore", invalid="ignore"):
        gc = np.where(temiz, 100.0 * (nC + nG) / win, np.nan)
        oe = np.where(temiz & (nC > 0) & (nG > 0), nCG * win / (nC * nG), 0.0)
    aday = temiz & (gc > gc_th) & (oe > oe_th)

    # birleştirme: örtüşen ya da bitişik aday pencereler tek ada
    s, e = bas[aday], son[aday]
    adalar = []
    if len(s):
        cs, ce = int(s[0]), int(e[0])
        for a, b in zip(s[1:].tolist(), e[1:].tolist()):
            if a <= ce:
                ce = max(ce, b)
            else:
                adalar.append((cs, ce))
                cs, ce = a, b
        adalar.append((cs, ce))
    birlesik = len(adalar)
    adalar = [(a, b) for a, b in adalar if b - a >= min_len]

    rows = []
    for a, b in adalar:
        L = b - a
        c, g = int(kC[b] - kC[a]), int(kG[b] - kG[a])
        cg = int(kCG[b - 1] - kCG[a])
        o = cg * L / (c * g) if c and g else 0.0
        rows.append({"chrom": "chr21", "start": a, "end": b, "name": f"rule_CpG:{cg}",
                     "score": int(round(min(o, 2.0) * 500)), "length": L,
                     "gc": round(100 * (c + g) / L, 2), "oe": round(o, 3), "cpg": cg})
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "name", "score", "length", "gc", "oe", "cpg"])
    sayim = {"pencere_toplam": int(len(bas)), "pencere_N_siz": int(temiz.sum()),
             "pencere_N_iceren": int((~temiz).sum()), "aday_pencere": int(aday.sum()),
             "birlesik_bolge": birlesik, "ada_ge_min_len": len(df)}
    pen = {"bas": bas, "gc": gc, "oe": oe}
    return df, sayim, pen


def ucsc_karsilastir(df, ucsc, L, tekrar):
    mk = np.zeros(L, dtype=bool)
    mu = np.zeros(L, dtype=bool)
    for a, b in zip(df["start"], df["end"]):
        mk[a:b] = True
    for a, b in zip(ucsc["start"], ucsc["end"]):
        mu[a:b] = True
    kes = int((mk & mu).sum())
    kb, ub = int(mk.sum()), int(mu.sum())
    yak = int(sum(mk[a:b].any() for a, b in zip(ucsc["start"], ucsc["end"])))
    ort = int(sum(mu[a:b].any() for a, b in zip(df["start"], df["end"])))
    tek = [int(tekrar[a:b].sum()) for a, b in zip(df["start"], df["end"])]
    return {"kural_ada": len(df), "ucsc_ada": len(ucsc), "ucsc_yakalanan_ada": yak,
            "ucsc_ile_ortusen_kural_adasi": ort, "kesisim_bp": kes, "kural_bp": kb, "ucsc_bp": ub,
            "baz_duyarlilik": round(kes / ub, 4), "baz_kesinlik": round(kes / kb, 4) if kb else None,
            "jaccard": round(kes / (kb + ub - kes), 4),
            "ada_bazlarinda_tekrar_orani": round(sum(tek) / kb, 4) if kb else None,
            "cogunlugu_tekrar_olan_ada": int(sum(t > (b - a) / 2 for t, a, b in zip(tek, df["start"], df["end"])))}


def sekil_uzunluk(dfs, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, (ad, df) in zip(axes, dfs.items()):
        ax.hist(df["length"], bins=np.arange(200, 3050, 100), color="steelblue", edgecolor="k", alpha=0.85)
        ax.axvline(df["length"].median(), color="red", ls="--", label=f"Medyan = {df['length'].median():.0f} bp")
        ax.set_title(f"{ad}: {len(df):,} ada".replace(",", "."))
        ax.set_xlabel("Ada uzunluğu (bp; 3 kb üstü gösterilmedi)")
        ax.legend()
    axes[0].set_ylabel("Ada sayısı")
    fig.suptitle("Kural tabanlı adalar – uzunluk dağılımı (tüm chr21)")
    plt.tight_layout()
    plt.savefig(path, dpi=120)
    plt.close()


def sekil_konum(dfs, ucsc, L, path):
    bins = np.arange(0, L + 1_000_000, 1_000_000)
    fig, ax = plt.subplots(figsize=(11, 3.6))
    for ad, df in dfs.items():
        h, _ = np.histogram(df["start"], bins)
        ax.step(bins[:-1] / 1e6, h, where="post", label=f"Kural ({ad})")
    h, _ = np.histogram(ucsc["start"], bins)
    ax.step(bins[:-1] / 1e6, h, where="post", color="green", label="UCSC")
    ax.set_xlabel("chr21 konumu (Mb)")
    ax.set_ylabel("Ada sayısı / Mb")
    ax.set_title("Adaların kromozom boyunca dağılımı")
    ax.legend()
    plt.tight_layout()
    plt.savefig(path, dpi=120)
    plt.close()


def sekil_ucsc_cevresi(pen, df, ucsc, path, n=4):
    # en uzun 4 UCSC adası ve iki yanındaki 1 kb: GC ve o/e izleri, maskesiz tarama
    sec = ucsc.assign(L=ucsc["end"] - ucsc["start"]).nlargest(n, "L").sort_values("start")
    fig, axes = plt.subplots(n, 1, figsize=(11, 2.6 * n), squeeze=False)
    for ax, (_, isl) in zip(axes[:, 0], sec.iterrows()):
        sol, sag = isl["start"] - 1000, isl["end"] + 1000
        m = (pen["bas"] >= sol) & (pen["bas"] + 200 <= sag)
        x = pen["bas"][m] / 1e6
        ax.plot(x, pen["gc"][m], "b-", lw=1)
        ax.axhline(50, color="b", ls=":", alpha=0.5)
        ax2 = ax.twinx()
        ax2.plot(x, pen["oe"][m], color="darkorange", lw=1)
        ax2.axhline(0.6, color="darkorange", ls=":", alpha=0.5)
        ax.axvspan(isl["start"] / 1e6, isl["end"] / 1e6, color="green", alpha=0.25)
        for a, b in zip(df["start"], df["end"]):
            if a < sag and b > sol:
                ax.axvspan(max(a, sol) / 1e6, min(b, sag) / 1e6, color="red", alpha=0.15)
        ax.set_xlim(sol / 1e6, sag / 1e6)
        ax.set_ylabel("GC %", color="b")
        ax2.set_ylabel("CpG o/e", color="darkorange")
        ax.ticklabel_format(axis="x", useOffset=False, style="plain")
        ax.set_title(f"{isl['name']}  [{isl['start']:,}–{isl['end']:,}]".replace(",", "."))
    axes[-1, 0].set_xlabel("chr21 konumu (Mb)")
    handles = [plt.Line2D([], [], color="b", label="GC %"), plt.Line2D([], [], color="darkorange", label="CpG o/e"),
               Patch(color="green", alpha=0.25, label="UCSC adası"), Patch(color="red", alpha=0.15, label="Kural tabanlı ada")]
    fig.legend(handles=handles, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 1.0), frameon=False)
    fig.suptitle("Kayan pencere (200 bp / 50 bp) – en uzun 4 UCSC adası ve iki yanındaki 1 kb", y=1.03)
    plt.tight_layout()
    plt.savefig(path, dpi=120, bbox_inches="tight")
    plt.close()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(os.path.dirname(args.out_bed) or ".", exist_ok=True)

    raw = read_fasta_raw(args.fasta)
    L = len(raw)
    tekrar = np.frombuffer(raw.encode("ascii"), dtype=np.uint8) >= ord("a")
    ucsc = pd.read_csv(args.ucsc_bed, sep="\t", header=None, usecols=[0, 1, 2, 3],
                       names=["chrom", "start", "end", "name"])

    sonuc, dfs, pen0 = {}, {}, None
    for ad, maskeli in (("maskesiz", False), ("maskeli", True)):
        code = encode(raw, maskeli)
        df, sayim, pen = tara(code, args.win, args.step, args.gc, args.oe, args.min_len)
        dfs[ad] = df
        if ad == "maskesiz":
            pen0 = pen
        sonuc[ad] = {"sayimlar": sayim, "ucsc": ucsc_karsilastir(df, ucsc, L, tekrar),
                     "medyan_uzunluk": float(df["length"].median()), "en_uzun": int(df["length"].max()),
                     "ortalama_gc": round(float(df["gc"].mean()), 2), "ortalama_oe": round(float(df["oe"].mean()), 3)}
        df.to_csv(os.path.join(args.outdir, f"kural_tabanli_adalar_{ad}.csv"), index=False)
        if ad == "maskeli":  # maskesiz BED asıl teslim dosyasıdır (args.out_bed)
            df[["chrom", "start", "end", "name", "score"]].to_csv(
                os.path.join(args.outdir, "kural_tabanli_adalar_maskeli.bed"), sep="\t", header=False, index=False)
        print(ad, json.dumps(sonuc[ad], ensure_ascii=False))

    # asıl teslim: maskesiz tarama
    dfs["maskesiz"][["chrom", "start", "end", "name", "score"]].to_csv(
        args.out_bed, sep="\t", header=False, index=False)

    # filtre akış tablosu
    rows = []
    for ad in ("maskesiz", "maskeli"):
        s = sonuc[ad]["sayimlar"]
        rows += [
            {"tarama": ad, "adim": 1, "islem": "200 bp pencere / 50 bp adım (0. bazdan)", "sonra": s["pencere_toplam"]},
            {"tarama": ad, "adim": 2, "islem": "N içeren pencereler atlandı" + (" (tekrarlar N sayıldı)" if ad == "maskeli" else ""),
             "sonra": s["pencere_N_siz"]},
            {"tarama": ad, "adim": 3, "islem": f"GC > %{args.gc:g} ve o/e > {args.oe:g}", "sonra": s["aday_pencere"]},
            {"tarama": ad, "adim": 4, "islem": "örtüşen/bitişik pencereler birleştirildi", "sonra": s["birlesik_bolge"]},
            {"tarama": ad, "adim": 5, "islem": f"uzunluk ≥ {args.min_len} bp", "sonra": s["ada_ge_min_len"]},
        ]
    pd.DataFrame(rows).to_csv(os.path.join(args.outdir, "filtre_akis_tum.csv"), index=False)

    sekil_uzunluk(dfs, os.path.join(args.outdir, "sekil_uzunluk_dagilimi_tum.png"))
    sekil_konum(dfs, ucsc, L, os.path.join(args.outdir, "sekil_kromozom_dagilimi.png"))
    sekil_ucsc_cevresi(pen0, dfs["maskesiz"], ucsc, os.path.join(args.outdir, "sekil_kayan_pencere_ucsc_cevresi_tum.png"))

    ozet = {"uye": "Eylem Alkın (UyeB)", "kapsam": f"tüm chr21 (0–{L}), tek geçiş",
            "parametreler": {"pencere": args.win, "adim": args.step, "GC_yuzde": args.gc, "oe": args.oe,
                             "min_uzunluk": args.min_len},
            "teslim_bed": args.out_bed, "sonuc": sonuc, "tarih": datetime.now().strftime("%Y-%m-%d %H:%M")}
    with open(os.path.join(args.outdir, "ozet_tum.json"), "w") as f:
        json.dump(ozet, f, indent=2, ensure_ascii=False)
    with open(os.path.join(args.outdir, "yazilim_surumleri.json"), "w") as f:
        json.dump({"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                   "matplotlib": matplotlib.__version__}, f, indent=2)
    print("Teslim:", args.out_bed)


if __name__ == "__main__":
    main()
