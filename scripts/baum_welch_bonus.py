#!/usr/bin/env python3
"""
Bonus 1 – HMM parametrelerinin Baum–Welch ile etiketsiz diziden öğrenilmesi

Amaç : Üye C, HMM parametrelerini UCSC adalarını etiket olarak kullanıp sayarak
       kestirdi. Burada aynı iki durumlu modelin (basit ve dinükleotit yayılım)
       parametrelerini UCSC etiketi kullanmadan, yalnızca chr21 dizisinden
       Baum–Welch (beklenti–ençoklama) algoritmasıyla öğreniyoruz (Durbin vd., 1998;
       Rabiner, 1989). Sonra öğrenilen parametrelerle Viterbi çalıştırıp adaları
       UCSC listesiyle ve TSS'lerle karşılaştırıyoruz.
Başlangıç: Her model iki başlangıçtan eğitilir:
         etiketsiz   : UCSC'den bağımsız, kaba bir tahmin (ADA durumu biraz GC'ce zengin,
                       dinükleotit modelde CpG için hiçbir ön bilgi yok)
         ucsc        : Üye C'nin UCSC adalarından saydığı parametreler
       Ek koşu (gecis_sabit): dinükleotit model, etiketsiz başlangıç; geçişler "adalar nadir
       ve ~1 kb" varsayımına sabitlenir, yalnızca yayılımlar öğrenilir.
Yöntem: Ölçekli ileri–geri ile beklenen sayımlar (E adımı), sayımların normalleştirilmesi
       (M adımı). Dizi N bloklarında bölünür; her parça başlangıç olasılığıyla başlar.
       Hız için ileri–geri ve Viterbi C'de yazıldı (scripts/hmm_cekirdek.c); betik onu
       gcc ile kendisi derler (Colab'da gcc vardır).
Doğrulama: (1) Küçük rastgele dizilerde E adımı ve Viterbi, bütün yolları tek tek
       sayan kaba kuvvet hesabıyla karşılaştırılır. (2) C Viterbi, Üye C'nin
       parametreleriyle Üye D'nin BED dosyalarını birebir üretmelidir. (3) Her
       iterasyonda log-olabilirlik azalmamalıdır.
Çıktı: results/bonus/baum_welch/ altında parametreler, iterasyon kaydı, BED dosyaları,
       karşılaştırma tablosu, şekil ve özet.

Çalıştırma (depo kök klasöründen):  python scripts/baum_welch_bonus.py
"""

import argparse
import ctypes
import itertools
import json
import os
import subprocess
import sys
import time
from datetime import datetime

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from degerlendirme_uyeE import bed_oku, maske, karsilastir, karistir, tss_orani  # noqa: E402
from viterbi_uyeD import read_fasta, encode, segments, ada_araliklari  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams["font.family"] = "DejaVu Sans"
BASES = "ACGT"
STATES = ["DISI", "ADA"]
L_KROM = 46_709_983


# ----------------------------------------------------------------------------- C çekirdeği
def cekirdek_yukle():
    d = os.path.dirname(os.path.abspath(__file__))
    c, so = os.path.join(d, "hmm_cekirdek.c"), os.path.join(d, "hmm_cekirdek.so")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(c):
        subprocess.run(["gcc", "-O3", "-shared", "-fPIC", "-o", so, c, "-lm"], check=True)
    lib = ctypes.CDLL(so)
    dp = ctypes.POINTER(ctypes.c_double)
    lib.estep.restype = ctypes.c_double
    lib.estep.argtypes = [ctypes.c_void_p, ctypes.c_long, ctypes.c_int, dp, dp, dp, dp, dp, dp, dp, dp]
    lib.viterbi.restype = ctypes.c_double
    lib.viterbi.argtypes = [ctypes.c_void_p, ctypes.c_long, ctypes.c_int, dp, dp, dp, dp, ctypes.c_void_p]
    return lib


def _p(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


class Model:
    """pi[2], A[2,2], es[2,4] (basit), ed[2,4,4] = P(baz | önceki, durum)."""

    def __init__(self, pi, A, es, ed):
        self.pi = np.ascontiguousarray(pi, float)
        self.A = np.ascontiguousarray(A, float)
        self.es = np.ascontiguousarray(es, float)
        self.ed = np.ascontiguousarray(ed, float)

    def kopya(self):
        return Model(self.pi.copy(), self.A.copy(), self.es.copy(), self.ed.copy())

    def json(self):
        return {"start_probs": dict(zip(STATES, self.pi.tolist())),
                "transition_probs": {a: dict(zip(STATES, self.A[i].tolist())) for i, a in enumerate(STATES)},
                "emission_simple": {s: dict(zip(BASES, self.es[i].tolist())) for i, s in enumerate(STATES)},
                "emission_dinucleotide": {s: {p: dict(zip(BASES, self.ed[i, j].tolist())) for j, p in enumerate(BASES)}
                                          for i, s in enumerate(STATES)}}


def estep(lib, parcalar, model_no, m):
    c_pi, c_A, c_es, c_ed = np.zeros(2), np.zeros((2, 2)), np.zeros((2, 4)), np.zeros((2, 4, 4))
    ll = 0.0
    for x in parcalar:
        ll += lib.estep(x.ctypes.data, len(x), model_no, _p(m.pi), _p(m.A), _p(m.es), _p(m.ed),
                        _p(c_pi), _p(c_A), _p(c_es), _p(c_ed))
    return ll, c_pi, c_A, c_es, c_ed


def mstep(m, model_no, c_pi, c_A, c_es, c_ed, sahte=1.0, gecis_sabit=False):
    """Beklenen sayımları olasılığa çevirir; sıfır olasılık olmasın diye sayımlara 1 eklenir
    (Üye C'nin kestiriminde de aynı pseudocount kullanıldı)."""
    y = m.kopya()
    y.pi = (c_pi + sahte) / (c_pi + sahte).sum()
    if not gecis_sabit:
        y.A = (c_A + sahte) / (c_A + sahte).sum(axis=1, keepdims=True)
    if model_no == 0:
        y.es = (c_es + sahte) / (c_es + sahte).sum(axis=1, keepdims=True)
    else:
        y.ed = (c_ed + sahte) / (c_ed + sahte).sum(axis=2, keepdims=True)
        y.es = (c_es + sahte) / (c_es + sahte).sum(axis=1, keepdims=True)
    return y


def baum_welch(lib, parcalar, model_no, m0, en_fazla=200, tol=1e-9, gecis_sabit=False):
    m, kayit, onceki = m0.kopya(), [], None
    for it in range(en_fazla + 1):
        ll, *c = estep(lib, parcalar, model_no, m)
        kayit.append({"iterasyon": it, "log_olabilirlik": ll,
                      "P_DISI_ADA": m.A[0, 1], "P_ADA_DISI": m.A[1, 0],
                      "ADA_GC": m.es[1, 1] + m.es[1, 2] if model_no == 0 else None,
                      "ADA_P_G_C": m.ed[1, 1, 2], "DISI_P_G_C": m.ed[0, 1, 2]})
        if onceki is not None:
            if ll < onceki - 1e-6 * abs(onceki):
                raise RuntimeError(f"log-olabilirlik azaldı: {onceki} → {ll}")
            if (ll - onceki) < tol * abs(onceki):
                break
        onceki = ll
        if it == en_fazla:
            break
        m = mstep(m, model_no, *c, gecis_sabit=gecis_sabit)
    return m, pd.DataFrame(kayit)


def viterbi_ada(lib, parcalar, konumlar, model_no, m):
    araliklar = []
    for x, (bas, _) in zip(parcalar, konumlar):
        yol = np.zeros(len(x), dtype=np.uint8)
        lib.viterbi(x.ctypes.data, len(x), model_no, _p(m.pi), _p(m.A), _p(m.es), _p(m.ed), yol.ctypes.data)
        araliklar += ada_araliklari(yol, bas)
    return pd.DataFrame(araliklar, columns=["start", "end"])


# ----------------------------------------------------------------------------- doğrulama
def kaba_kuvvet(x, model_no, m):
    """Bütün 2^n yolu sayar: log P(x), durum olasılıkları, geçiş beklentileri, en iyi yol."""
    n = len(x)
    def e(s, t):
        return m.es[s, x[t]] if (model_no == 0 or t == 0) else m.ed[s, x[t - 1], x[t]]
    toplam, gam, xi, en_iyi = 0.0, np.zeros((n, 2)), np.zeros((2, 2)), (-1, None)
    for yol in itertools.product((0, 1), repeat=n):
        p = m.pi[yol[0]] * e(yol[0], 0)
        for t in range(1, n):
            p *= m.A[yol[t - 1], yol[t]] * e(yol[t], t)
        toplam += p
        for t in range(n):
            gam[t, yol[t]] += p
        for t in range(1, n):
            xi[yol[t - 1], yol[t]] += p
        if p > en_iyi[0]:
            en_iyi = (p, yol)
    return np.log(toplam), gam / toplam, xi / toplam, np.array(en_iyi[1]), np.log(en_iyi[0])


def dogrulama(lib):
    rng = np.random.default_rng(7)
    sonuc = []
    for deneme in range(20):
        n = int(rng.integers(2, 11))
        x = rng.integers(0, 4, n).astype(np.int8)
        A = rng.dirichlet([1, 1], 2); es = rng.dirichlet([1] * 4, 2); ed = rng.dirichlet([1] * 4, (2, 4))
        m = Model(rng.dirichlet([1, 1]), A, es, ed)
        for model_no in (0, 1):
            ll, c_pi, c_A, c_es, c_ed = estep(lib, [x], model_no, m)
            ll_k, gam, xi, yol_k, vll_k = kaba_kuvvet(x, model_no, m)
            yol = np.zeros(n, dtype=np.uint8)
            vll = lib.viterbi(x.ctypes.data, n, model_no, _p(m.pi), _p(m.A), _p(m.es), _p(m.ed), yol.ctypes.data)
            sonuc.append(max(abs(ll - ll_k), np.abs(c_pi - gam[0]).max(), np.abs(c_A - xi).max(), abs(vll - vll_k)))
            # en iyi yol eşitlik durumunda farklı olabilir; olasılığı aynı olmalı
    hata = float(max(sonuc))
    assert hata < 1e-9, f"kaba kuvvetle uyuşmadı (en büyük fark {hata})"
    return hata


# ----------------------------------------------------------------------------- yardımcılar
def ucsc_modeli(yol):
    P = json.load(open(yol))
    return Model([P["start_probs"][s] for s in STATES],
                 [[P["transition_probs"][a][b] for b in STATES] for a in STATES],
                 [[P["emission_simple"][s][b] for b in BASES] for s in STATES],
                 [[[P["emission_dinucleotide"][s][p][c] for c in BASES] for p in BASES] for s in STATES])


def etiketsiz_model():
    """UCSC'ye bakmadan kaba başlangıç: ADA durumu nadir, birkaç yüz baz sürer ve biraz GC'ce
    zengindir. Dinükleotit yayılımı önceki bazdan bağımsız başlar (CpG bilgisi verilmez)."""
    es = np.array([[0.30, 0.20, 0.20, 0.30], [0.20, 0.30, 0.30, 0.20]])
    ed = np.repeat(es[:, None, :], 4, axis=1)
    return Model([0.99, 0.01], [[1 - 1e-4, 1e-4], [1e-3, 1 - 1e-3]], es, ed)


def ada_ozellik(df, code):
    """Ada başına uzunluk, GC ve CpG o/e (klasik ölçüt için)."""
    sat = []
    for a, b in zip(df["start"], df["end"]):
        s = code[a:b]
        L = b - a; c = int((s == 1).sum()); g = int((s == 2).sum())
        cg = int(((s[:-1] == 1) & (s[1:] == 2)).sum())
        sat.append((L, (c + g) / L, cg * L / (c * g) if c and g else 0.0))
    return pd.DataFrame(sat, columns=["uzunluk", "gc", "oe"])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fasta", default="data/ham/chr21.fa.gz")
    p.add_argument("--params", default="results/uyeC/hmm_parametreleri.json")
    p.add_argument("--ucsc-bed", default="data/islenmis/chr21_cpgIslands.bed")
    p.add_argument("--n-bed", default="data/islenmis/chr21_N_bolgeleri.bed")
    p.add_argument("--tss-bed", default="data/islenmis/chr21_TSS.bed")
    p.add_argument("--out", default="results/bonus/baum_welch")
    p.add_argument("--karistirma", type=int, default=1000)
    p.add_argument("--tohum", type=int, default=21)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t0 = time.time()
    lib = cekirdek_yukle()

    hata = dogrulama(lib)
    print(f"Doğrulama 1: kaba kuvvetle en büyük fark {hata:.1e}")

    code = encode(read_fasta(a.fasta))
    konumlar = segments(code)
    parcalar = [np.ascontiguousarray(code[s:e]) for s, e in konumlar]
    print(f"{len(parcalar)} N içermeyen parça, {sum(map(len, parcalar)):,} baz")

    ucsc = bed_oku(a.ucsc_bed); mu = maske(ucsc)
    m_ucsc = ucsc_modeli(a.params)

    # Doğrulama 2: C Viterbi Üye D'nin sonuçlarını birebir üretmeli
    for model_no, dosya in ((0, "results/hmm_adalari_basit.bed"), (1, "results/hmm_adalari_gelismis.bed")):
        df = viterbi_ada(lib, parcalar, konumlar, model_no, m_ucsc)
        ref = bed_oku(dosya)
        ayni = len(df) == len(ref) and (df["start"].values == ref["start"].values).all() and (df["end"].values == ref["end"].values).all()
        print(f"Doğrulama 2 ({dosya}): {len(df)} ada, Üye D ile aynı: {ayni}")
        assert ayni

    # TSS ve karıştırma için N dışı aralıklar
    nm = maske(bed_oku(a.n_bed))
    d = np.diff(np.concatenate(([1], nm.astype(np.int8), [1])))
    izinli = (np.flatnonzero(d == -1), np.flatnonzero(d == 1))
    tss = pd.read_csv(a.tss_bed, sep="\t", header=None)[1].to_numpy()
    tss = tss[~nm[tss]]
    rng = np.random.default_rng(a.tohum)

    satirlar, egriler, parametreler = [], {}, {"ucsc_sayim": m_ucsc.json()}
    sabit = etiketsiz_model()
    sabit.A = np.array([[1 - 1e-5, 1e-5], [1e-3, 1 - 1e-3]])   # ~100 kb'de bir ada, ~1 kb uzunluk (Illingworth ve Bird, 2009)
    kosular = [("basit", 0, "etiketsiz", etiketsiz_model(), False), ("basit", 0, "ucsc", m_ucsc, False),
               ("dinukleotit", 1, "etiketsiz", etiketsiz_model(), False), ("dinukleotit", 1, "ucsc", m_ucsc, False),
               ("dinukleotit", 1, "gecis_sabit", sabit, True)]
    for model_ad, model_no, bas_ad, m0, gs in kosular:
        if True:
            t1 = time.time()
            m, kayit = baum_welch(lib, parcalar, model_no, m0, gecis_sabit=gs)
            sure = time.time() - t1
            ad = f"{model_ad}_{bas_ad}"
            kayit.to_csv(f"{a.out}/iterasyonlar_{ad}.csv", index=False)
            egriler[ad] = kayit
            parametreler[f"bw_{ad}"] = m.json()
            ll0 = estep(lib, parcalar, model_no, m_ucsc)[0]
            df = viterbi_ada(lib, parcalar, konumlar, model_no, m)
            df.assign(chrom="chr21", name=[f"bw_{ad}_{i+1}" for i in range(len(df))], score=0)[
                ["chrom", "start", "end", "name", "score"]].to_csv(f"{a.out}/bw_{ad}.bed.gz", sep="\t", header=False, index=False, compression="gzip")
            oz = ada_ozellik(df, code)
            k = karsilastir(df, ucsc, mu)
            bas, son = df["start"].to_numpy(), df["end"].to_numpy()
            gozlenen = tss_orani(bas, son, tss)
            rast = np.array([tss_orani(*karistir(son - bas, izinli, rng), tss) for _ in range(a.karistirma)])
            satirlar.append({
                "model": model_ad, "baslangic": bas_ad, "iterasyon": int(kayit["iterasyon"].iloc[-1]),
                "sure_sn": round(sure, 1),
                "log_olabilirlik": round(kayit["log_olabilirlik"].iloc[-1], 1),
                "ucsc_param_log_olabilirlik": round(ll0, 1),
                "P_DISI_ADA": m.A[0, 1], "P_ADA_DISI": m.A[1, 0],
                "ort_ada_uzunlugu_model": round(1 / m.A[1, 0], 1),
                "ADA_GC": round(m.es[1, 1] + m.es[1, 2], 4) if model_no == 0 else None,
                "ADA_P_G_C": round(m.ed[1, 1, 2], 4) if model_no == 1 else None,
                "DISI_P_G_C": round(m.ed[0, 1, 2], 4) if model_no == 1 else None,
                "medyan_uzunluk": float(oz["uzunluk"].median()) if len(oz) else None,
                "medyan_gc": round(float(oz["gc"].median()), 3) if len(oz) else None,
                "medyan_oe": round(float(oz["oe"].median()), 3) if len(oz) else None,
                "klasik_olcutu_saglayan": int(((oz["uzunluk"] >= 200) & (oz["gc"] > 0.5) & (oz["oe"] > 0.6)).sum()),
                **k,
                "tss_ada_icinde": round(gozlenen, 4), "tss_rastgele": round(rast.mean(), 4),
                "tss_kat": round(gozlenen / rast.mean(), 2) if rast.mean() else None,
            })
            print({kk: satirlar[-1][kk] for kk in ("model", "baslangic", "iterasyon", "sure_sn", "ada_sayisi",
                                                  "ucsc_yakalanan_ada", "baz_F1", "jaccard", "tss_kat")})

    tablo = pd.DataFrame(satirlar)
    tablo.to_csv(f"{a.out}/karsilastirma.csv", index=False)
    json.dump(parametreler, open(f"{a.out}/parametreler.json", "w"), ensure_ascii=False, indent=1)

    # şekil: log-olabilirlik eğrileri
    fig, ax = plt.subplots(figsize=(7, 4))
    renk = {"basit_etiketsiz": "#D9661F", "basit_ucsc": "#F2A65A", "dinukleotit_etiketsiz": "#1E6FB8", "dinukleotit_ucsc": "#8CC4F2", "dinukleotit_gecis_sabit": "#0F2A44"}
    for ad, k in egriler.items():
        ax.plot(k["iterasyon"], k["log_olabilirlik"] / 1e6, color=renk[ad], lw=2, label=ad.replace("_", ", "))
    ax.set_xlabel("Baum–Welch iterasyonu"); ax.set_ylabel("log-olabilirlik (milyon)")
    ax.spines[["top", "right"]].set_visible(False); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(f"{a.out}/sekil_log_olabilirlik.png", dpi=150); plt.close(fig)

    json.dump({"tarih": datetime.now().strftime("%Y-%m-%d %H:%M"), "toplam_sure_sn": round(time.time() - t0, 1),
               "dogrulama_kaba_kuvvet_en_buyuk_fark": hata,
               "dogrulama_uyeD_ile_ayni": True, "karistirma": a.karistirma, "tohum": a.tohum,
               "numpy": np.__version__, "pandas": pd.__version__, "python": sys.version.split()[0]},
              open(f"{a.out}/ozet.json", "w"), ensure_ascii=False, indent=1)
    print(f"Bitti: {time.time() - t0:.0f} sn")


if __name__ == "__main__":
    main()
