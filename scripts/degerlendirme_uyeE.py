#!/usr/bin/env python3
"""
Üye E – Değerlendirme ve biyolojik bağlam (chr21, hg38)

Adımlar (--adim ile tek tek ya da 'hepsi'):
  degerlendirme : 4 yöntemin adalarını UCSC adalarıyla baz ve ada düzeyinde karşılaştırır
                  (bedtools intersect / jaccard ile aynı hesaplar, Python ile).
  uzunluk       : ada uzunluk dağılımı (4 yöntem + UCSC).
  esik          : pencere boyu ve eşikler değişince kural tabanlı sonucun nasıl değiştiği.
  tss           : chr21 TSS'lerini UCSC'den indirir (ya da --tss-dosya ile verilen dosyayı okur),
                  TSS–ada örtüşmesini rastgele karıştırma (bedtools shuffle, -excl N) ile karşılaştırır.
  iz            : UCSC Genome Browser'a yüklenecek özel iz dosyasını yazar.

Çalıştırma (deponun kök klasöründen):
  python scripts/degerlendirme_uyeE.py --adim hepsi
Koordinatlar 0 tabanlı, yarı açık (BED).
"""
import argparse
import gzip
import hashlib
import importlib.util
import json
import os
import platform
import urllib.request
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.family"] = "DejaVu Sans"   # Türkçe karakterler
KROM = "chr21"
L_KROM = 46_709_983

YONTEMLER = {   # ad -> (dosya, açıklama)
    "kural_maskesiz": ("results/kural_tabanli_adalar.bed", "Kural tabanlı, maskesiz"),
    "kural_maskeli": ("results/uyeB/tum_chr21/kural_tabanli_adalar_maskeli.bed", "Kural tabanlı, maskeli"),
    "hmm_basit": ("results/hmm_adalari_basit.bed", "HMM, basit"),
    "hmm_dinukleotit": ("results/hmm_adalari_gelismis.bed", "HMM, dinükleotit"),
}
RENK = {"kural_maskesiz": "#1E6FB8", "kural_maskeli": "#8CC4F2", "hmm_basit": "#D9661F",
        "hmm_dinukleotit": "#F2A65A", "hmm_dinukleotit_filtreli": "#8C3D0F", "ucsc": "#0F2A44"}
TSS_URL = ("https://api.genome.ucsc.edu/getData/track?"
           "genome=hg38;track=ncbiRefSeqCurated;chrom=chr21")


# ---------------------------------------------------------------- yardımcılar
def bed_oku(yol):
    d = pd.read_csv(yol, sep="\t", header=None, comment="#")
    d = d[d[0] == KROM]
    return pd.DataFrame({"start": d[1].astype(int), "end": d[2].astype(int)}).sort_values("start").reset_index(drop=True)


def maske(df, L=L_KROM):
    m = np.zeros(L, dtype=bool)
    for a, b in zip(df["start"], df["end"]):
        m[a:b] = True
    return m


def md5(yol):
    h = hashlib.md5()
    with open(yol, "rb") as f:
        for p in iter(lambda: f.read(1 << 20), b""):
            h.update(p)
    return h.hexdigest()


def karsilastir(df, ucsc, mu):
    """Baz düzeyi: bedtools intersect/jaccard ile aynı. Ada düzeyi: ≥1 bp örtüşme."""
    mk = maske(df)
    kes = int((mk & mu).sum()); kb = int(mk.sum()); ub = int(mu.sum())
    duy = kes / ub; kes_ = kes / kb if kb else 0.0
    # ada düzeyi
    ucsc_yak = np.array([mk[a:b].any() for a, b in zip(ucsc["start"], ucsc["end"])])
    ucsc_yari = np.array([mk[a:b].mean() >= 0.5 for a, b in zip(ucsc["start"], ucsc["end"])])
    bizim_ort = np.array([mu[a:b].any() for a, b in zip(df["start"], df["end"])])
    a_duy = ucsc_yak.mean(); a_kes = bizim_ort.mean() if len(df) else 0.0
    return {
        "ada_sayisi": len(df), "toplam_bp": kb,
        "baz_TP": kes, "baz_FP": kb - kes, "baz_FN": ub - kes,
        "baz_duyarlilik": round(duy, 4), "baz_kesinlik": round(kes_, 4),
        "baz_F1": round(2 * duy * kes_ / (duy + kes_), 4) if duy + kes_ else 0.0,
        "jaccard": round(kes / (kb + ub - kes), 4),
        "ucsc_yakalanan_ada": int(ucsc_yak.sum()),
        "ucsc_yarisi_kapsanan_ada": int(ucsc_yari.sum()),
        "ada_duyarlilik": round(a_duy, 4),
        "ucsc_ile_ortusen_ada": int(bizim_ort.sum()),
        "ada_kesinlik": round(a_kes, 4),
        "ada_F1": round(2 * a_duy * a_kes / (a_duy + a_kes), 4) if a_duy + a_kes else 0.0,
    }


def yontemleri_oku(kok):
    d = {k: bed_oku(os.path.join(kok, v[0])) for k, v in YONTEMLER.items()}
    # Tartışmada önerilen son filtre: dinükleotit HMM adalarından ≥200 bp ve o/e > 0,6 olanlar
    h = pd.read_csv(os.path.join(kok, "results/uyeD/hmm_adalari_gelismis.csv"))
    f = h[(h["length"] >= 200) & (h["oe"] > 0.6)]
    d["hmm_dinukleotit_filtreli"] = f[["start", "end"]].sort_values("start").reset_index(drop=True)
    return d


ACIKLAMA = {**{k: v[1] for k, v in YONTEMLER.items()},
            "hmm_dinukleotit_filtreli": "HMM, dinükleotit + filtre (≥200 bp, o/e > 0,6)"}


# ---------------------------------------------------------------- adımlar
def adim_degerlendirme(a, out):
    ucsc = bed_oku(a.ucsc_bed); mu = maske(ucsc)
    d = yontemleri_oku(a.kok)
    rows = [{"yontem": k, "aciklama": ACIKLAMA[k], **karsilastir(v, ucsc, mu)} for k, v in d.items()]
    t = pd.DataFrame(rows)
    t.to_csv(f"{out}/degerlendirme_tablosu.csv", index=False)
    print(t[["aciklama", "ada_sayisi", "ucsc_yakalanan_ada", "baz_duyarlilik", "baz_kesinlik",
             "baz_F1", "jaccard", "ada_duyarlilik", "ada_kesinlik", "ada_F1"]].to_string(index=False))

    # şekil: baz ve ada düzeyi duyarlılık/kesinlik
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    x = np.arange(len(t)); w = 0.38
    for i, (duz, ad) in enumerate([("baz", "Baz düzeyi"), ("ada", "Ada düzeyi")]):
        ax[i].bar(x - w / 2, t[f"{duz}_duyarlilik"], w, color="#1E6FB8", label="Duyarlılık")
        ax[i].bar(x + w / 2, t[f"{duz}_kesinlik"], w, color="#D9661F", label="Kesinlik")
        for xi, (s, k) in enumerate(zip(t[f"{duz}_duyarlilik"], t[f"{duz}_kesinlik"])):
            ax[i].text(xi - w / 2, s + 0.01, f"{s:.2f}".replace(".", ","), ha="center", fontsize=9)
            ax[i].text(xi + w / 2, k + 0.01, f"{k:.2f}".replace(".", ","), ha="center", fontsize=9)
        ax[i].set_xticks(x); ax[i].set_xticklabels([ACIKLAMA[k].replace(", ", ",\n").replace(" + ", "\n+ ")
                                                     for k in t["yontem"]], fontsize=9)
        ax[i].set_title(ad); ax[i].set_ylim(0, 1.08)
        ax[i].spines[["top", "right"]].set_visible(False)
    ax[0].set_ylabel("Oran"); ax[0].legend(frameon=False, loc="upper right")
    fig.suptitle("UCSC adalarına göre değerlendirme (chr21, 446 ada)")
    fig.tight_layout(); fig.savefig(f"{out}/sekil_degerlendirme.png", dpi=150); plt.close(fig)
    return t


def adim_uzunluk(a, out):
    d = yontemleri_oku(a.kok); d.pop("hmm_dinukleotit_filtreli")
    d["ucsc"] = bed_oku(a.ucsc_bed)
    rows = []
    fig, ax = plt.subplots(figsize=(9, 5))
    for k, v in d.items():
        L = (v["end"] - v["start"]).to_numpy()
        rows.append({"yontem": k, "ada": len(L), "min": int(L.min()), "Q1": float(np.percentile(L, 25)),
                     "medyan": float(np.median(L)), "Q3": float(np.percentile(L, 75)), "max": int(L.max()),
                     "ortalama": round(float(L.mean()), 1), "ge200": int((L >= 200).sum()),
                     "ge500": int((L >= 500).sum())})
        xs = np.sort(L); ys = np.arange(1, len(xs) + 1) / len(xs)
        ax.step(xs, ys, where="post", lw=2.6 if k == "ucsc" else 1.8, color=RENK[k],
                label=f"{ACIKLAMA.get(k, 'UCSC')} (medyan {int(np.median(L))} bp)")
    ax.set_xscale("log"); ax.set_xlabel("Ada uzunluğu (bp, log ölçek)")
    ax.set_ylabel("Birikimli oran"); ax.axvline(200, ls=":", c="k", lw=0.8)
    ax.set_title("Ada uzunluk dağılımı"); ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{out}/sekil_uzunluk_dagilimi.png", dpi=150); plt.close(fig)
    t = pd.DataFrame(rows); t.to_csv(f"{out}/uzunluk_ozeti.csv", index=False)
    print(t.to_string(index=False))


def adim_esik(a, out):
    """Kural tabanlı taramayı (Üye B'nin fonksiyonu) farklı parametrelerle tekrar çalıştırır."""
    spec = importlib.util.spec_from_file_location("kuralB", os.path.join(a.kok, "scripts/kural_tabanli_tarama_tum_uyeB.py"))
    kB = importlib.util.module_from_spec(spec); spec.loader.exec_module(kB)
    raw = kB.read_fasta_raw(a.fasta)
    ucsc = bed_oku(a.ucsc_bed); mu = maske(ucsc)
    VARS = [("varsayılan", 200, 50, 50, 0.6, 200),
            ("pencere 100", 100, 25, 50, 0.6, 200), ("pencere 300", 300, 50, 50, 0.6, 300),
            ("pencere 500", 500, 50, 50, 0.6, 500),
            ("GC > %45", 200, 50, 45, 0.6, 200), ("GC > %55", 200, 50, 55, 0.6, 200),
            ("o/e > 0,5", 200, 50, 50, 0.5, 200), ("o/e > 0,7", 200, 50, 50, 0.7, 200),
            ("Takai–Jones (500 bp, GC %55, o/e 0,65)", 500, 50, 55, 0.65, 500)]
    rows = []
    for maskeli in (False, True):
        code = kB.encode(raw, maskeli)
        for ad, win, step, gc, oe, ml in VARS:
            df, _, _ = kB.tara(code, win, step, gc, oe, ml)
            r = karsilastir(df[["start", "end"]], ucsc, mu)
            rows.append({"tarama": "maskeli" if maskeli else "maskesiz", "ayar": ad, "pencere": win,
                         "adim": step, "gc_esik": gc, "oe_esik": oe, "min_uzunluk": ml,
                         **{k: r[k] for k in ["ada_sayisi", "ucsc_yakalanan_ada", "baz_duyarlilik",
                                               "baz_kesinlik", "baz_F1", "jaccard"]}})
            print(f"{rows[-1]['tarama']:9s} {ad:40s} ada={r['ada_sayisi']:5d} yak={r['ucsc_yakalanan_ada']:3d} "
                  f"duy={r['baz_duyarlilik']:.3f} kes={r['baz_kesinlik']:.3f} F1={r['baz_F1']:.3f}")
    t = pd.DataFrame(rows); t.to_csv(f"{out}/esik_duyarlilik_tablosu.csv", index=False)
    return t


def tss_indir(hedef_json):
    with urllib.request.urlopen(TSS_URL, timeout=120) as r:
        veri = r.read()
    with open(hedef_json, "wb") as f:
        f.write(veri)


def tss_tablosu(yol):
    """UCSC API JSON'u ya da Table Browser çıktısını (ncbiRefSeq/refGene/knownGene) okur;
    TSS = + iplikte txStart, − iplikte txEnd − 1."""
    if yol.endswith(".json"):
        j = json.load(open(yol))
        kayit = j.get("ncbiRefSeqCurated") or next(v for v in j.values() if isinstance(v, list))
        d = pd.DataFrame(kayit)
    else:
        d = pd.read_csv(yol, sep="\t")
        d.columns = [c.lstrip("#") for c in d.columns]
    d = d[d["chrom"] == KROM]
    tss = np.where(d["strand"] == "+", d["txStart"], d["txEnd"] - 1).astype(int)
    gen = d["name2"] if "name2" in d else d.get("geneSymbol", d["name"])
    t = pd.DataFrame({"chrom": KROM, "start": tss, "end": tss + 1, "transkript": d["name"].values,
                      "gen": gen.values, "strand": d["strand"].values})
    return t.sort_values(["start", "strand"]).reset_index(drop=True)


def karistir(uzunluklar, izinli, rng):
    """bedtools shuffle -excl N gibi: her ada aynı uzunlukla, tamamı N dışı kalacak rastgele bir yere konur
    (adaların birbiriyle örtüşmesine izin verilir; bedtools shuffle'ın varsayılanı)."""
    s_, e_ = izinli
    boy = e_ - s_
    kum_ = np.concatenate(([0], np.cumsum(boy)))
    bas = np.empty(len(uzunluklar), dtype=np.int64)
    bekleyen = np.arange(len(uzunluklar))
    while len(bekleyen):
        u = rng.integers(0, kum_[-1], len(bekleyen))
        j = np.searchsorted(kum_, u, side="right") - 1
        b = s_[j] + (u - kum_[j])
        ok = b + uzunluklar[bekleyen] <= e_[j]           # ada aralığın dışına (N'ye) taşmasın
        bas[bekleyen[ok]] = b[ok]
        bekleyen = bekleyen[~ok]
    return bas, bas + uzunluklar


def tss_orani(bas, son, tss):
    """Bir adanın içine düşen TSS oranı (bedtools intersect -u ile aynı); adalar örtüşebilir."""
    o = np.argsort(bas)
    b, e = bas[o], np.maximum.accumulate(son[o])
    i = np.searchsorted(b, tss, side="right") - 1
    return float(np.mean((i >= 0) & (tss < e[np.maximum(i, 0)])))


def adim_tss(a, out):
    """TSS kaynağı: depodaki data/islenmis/chr21_TSS.bed (varsayılan) ya da --tss-dosya indir
    (UCSC'den yeniden indirir) ya da elle verilen bir JSON/TSV dosyası."""
    if a.tss_dosya is None and os.path.exists(a.tss_bed):
        b = pd.read_csv(a.tss_bed, sep="\t", header=None, names=["chrom", "start", "end", "gen", "skor", "strand"])
        tek = b[b["chrom"] == KROM].reset_index(drop=True)
        print(f"TSS: {a.tss_bed} ({len(tek)} TSS, {tek['gen'].nunique()} gen, MD5 {md5(a.tss_bed)})")
    else:
        kaynak = a.tss_json if a.tss_dosya in (None, "indir") else a.tss_dosya
        if a.tss_dosya in (None, "indir"):
            os.makedirs(os.path.dirname(a.tss_json), exist_ok=True)
            print("TSS verisi UCSC'den indiriliyor:", TSS_URL)
            tss_indir(kaynak)
            bilgi = {"url": TSS_URL, "iz": "ncbiRefSeqCurated (NCBI RefSeq, yalnız NM_/NR_ kayıtları)",
                     "genom": "hg38", "kromozom": KROM,
                     "indirme_tarihi": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
                     "md5": md5(kaynak), "boyut_bayt": os.path.getsize(kaynak)}
            json.dump(bilgi, open(a.tss_bilgi, "w"), ensure_ascii=False, indent=2)
        t = tss_tablosu(kaynak)
        g = t.groupby(["start", "strand"], sort=True).agg(gen=("gen", "first"), skor=("gen", "size")).reset_index()
        tek = g.assign(chrom=KROM, end=g["start"] + 1)[["chrom", "start", "end", "gen", "skor", "strand"]]
        tek.to_csv(a.tss_bed, sep="\t", header=False, index=False)   # aynı konumdaki transkriptler tek TSS
        print(f"{len(t)} transkript, {len(tek)} farklı TSS, {tek['gen'].nunique()} gen")

    nbed = bed_oku(a.n_bed)
    nm = maske(nbed)
    izin_s = np.flatnonzero(np.diff(np.concatenate(([1], nm.astype(np.int8), [1]))) == -1)
    izin_e = np.flatnonzero(np.diff(np.concatenate(([1], nm.astype(np.int8), [1]))) == 1)
    izinli = (izin_s, izin_e)
    tss = tek["start"].to_numpy()
    tss = tss[~nm[tss]]                                   # N içine düşen TSS yok sayılır
    d = yontemleri_oku(a.kok); d["ucsc"] = bed_oku(a.ucsc_bed)
    rng = np.random.default_rng(a.tohum)
    rows, mesafe = [], {}
    for k, v in d.items():
        bas, son = v["start"].to_numpy(), v["end"].to_numpy()
        gozlenen = tss_orani(bas, son, tss)
        L = son - bas
        rast = np.array([tss_orani(*karistir(L, izinli, rng), tss) for _ in range(a.karistirma)])
        # adalar açısından: TSS'ye ≤1 kb uzaklıkta olan ada oranı
        ts = np.sort(tss)
        i = np.searchsorted(ts, bas)
        sol = np.where(i > 0, bas - ts[np.maximum(i - 1, 0)], np.inf)
        j = np.searchsorted(ts, son)
        sag = np.where(j < len(ts), ts[np.minimum(j, len(ts) - 1)] - (son - 1), np.inf)
        icinde = np.searchsorted(ts, son) > np.searchsorted(ts, bas)
        uzak = np.where(icinde, 0, np.minimum(sol, sag))
        mesafe[k] = uzak
        rows.append({"yontem": k, "aciklama": ACIKLAMA.get(k, "UCSC adaları"), "ada": len(v),
                     "tss_ada_icinde_orani": round(gozlenen, 4),
                     "rastgele_ortalama": round(rast.mean(), 4), "rastgele_sd": round(rast.std(), 4),
                     "kat_zenginlesme": round(gozlenen / rast.mean(), 2) if rast.mean() else None,
                     "p_empirik": round((1 + (rast >= gozlenen).sum()) / (1 + len(rast)), 4),
                     "tss_1kb_icindeki_ada_orani": round((uzak <= 1000).mean(), 4),
                     "medyan_tss_uzakligi_bp": float(np.median(uzak))})
        print(rows[-1])
    r = pd.DataFrame(rows); r.to_csv(f"{out}/tss_ada_ortusmesi.csv", index=False)

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    x = np.arange(len(r)); w = 0.38
    ax[0].bar(x - w / 2, 100 * r["tss_ada_icinde_orani"], w, color="#1E6FB8", label="Gözlenen")
    ax[0].bar(x + w / 2, 100 * r["rastgele_ortalama"], w, color="#B8C4D0", label="Rastgele (karıştırma)")
    ax[0].set_xticks(x); ax[0].set_xticklabels([s.replace(", ", ",\n").replace(" + ", "\n+ ") for s in r["aciklama"]], fontsize=8)
    ax[0].set_ylabel("Ada içine düşen TSS (%)"); ax[0].legend(frameon=False)
    ax[0].set_title("TSS'lerin adalarla örtüşmesi")
    for k in ["ucsc", "kural_maskeli", "hmm_dinukleotit", "kural_maskesiz"]:
        u = np.clip(mesafe[k], 1, None)
        xs = np.sort(u); ys = np.arange(1, len(xs) + 1) / len(xs)
        ax[1].step(xs, ys, where="post", color=RENK[k], lw=2, label=ACIKLAMA.get(k, "UCSC adaları"))
    ax[1].set_xscale("log"); ax[1].axvline(1000, ls=":", c="k", lw=0.8)
    ax[1].set_xlabel("Adanın en yakın TSS'ye uzaklığı (bp; 1 = TSS ada içinde)")
    ax[1].set_ylabel("Birikimli oran"); ax[1].legend(frameon=False, fontsize=8)
    ax[1].set_title("Adaların TSS'ye uzaklığı")
    for x_ in ax:
        x_.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{out}/sekil_tss.png", dpi=150); plt.close(fig)


def adim_iz(a, out):
    d = yontemleri_oku(a.kok); d.pop("hmm_dinukleotit_filtreli")
    renk = {"kural_maskesiz": "30,111,184", "kural_maskeli": "140,196,242",
            "hmm_basit": "217,102,31", "hmm_dinukleotit": "242,166,90"}
    yol = f"{out}/ucsc_ozel_iz.bed"
    with open(yol, "w") as f:
        f.write("browser position chr21:44,800,000-45,100,000\n")
        for k, v in d.items():
            f.write(f'track name="G10_{k}" description="Grup 10 - {ACIKLAMA[k]}" color={renk[k]} visibility=dense\n')
            for i, (s, e) in enumerate(zip(v["start"], v["end"])):
                f.write(f"{KROM}\t{s}\t{e}\t{k}_{i + 1}\n")
    print("Özel iz yazıldı:", yol)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--adim", default="hepsi",
                   choices=["hepsi", "degerlendirme", "uzunluk", "esik", "tss", "iz"])
    p.add_argument("--kok", default=".")
    p.add_argument("--fasta", default="data/ham/chr21.fa.gz")
    p.add_argument("--ucsc-bed", default="data/islenmis/chr21_cpgIslands.bed")
    p.add_argument("--n-bed", default="data/islenmis/chr21_N_bolgeleri.bed")
    p.add_argument("--tss-json", default="data/ham/chr21_ncbiRefSeqCurated.json")
    p.add_argument("--tss-bilgi", default="data/ham/TSS_INDIRME_BILGISI.json")
    p.add_argument("--tss-dosya", default=None, help="'indir' (UCSC'den yeniden indir) ya da elle indirilmiş JSON/TSV dosyası; verilmezse data/islenmis/chr21_TSS.bed kullanılır")
    p.add_argument("--tss-bed", default="data/islenmis/chr21_TSS.bed")
    p.add_argument("--karistirma", type=int, default=1000)
    p.add_argument("--tohum", type=int, default=2026)
    p.add_argument("--outdir", default="results/uyeE")
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    adimlar = ["degerlendirme", "uzunluk", "esik", "iz", "tss"] if a.adim == "hepsi" else [a.adim]
    for ad in adimlar:
        print(f"\n===== {ad} =====")
        globals()[f"adim_{ad}"](a, a.outdir)
    surum = {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
             "matplotlib": matplotlib.__version__,
             "calisma_zamani": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")}
    json.dump(surum, open(f"{a.outdir}/yazilim_surumleri.json", "w"), indent=2)


if __name__ == "__main__":
    main()
