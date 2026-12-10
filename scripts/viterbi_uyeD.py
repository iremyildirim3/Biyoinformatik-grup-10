#!/usr/bin/env python3
"""
Üye D – Viterbi ile CpG adası tahmini (Rumeysa Şimşek)

Amaç : Üye C'nin HMM parametreleriyle (results/uyeC/hmm_parametreleri.json) iki
       durumlu (DISI / ADA) bir HMM'in en olası durum yolunu Viterbi algoritmasıyla
       bulmak; ardışık ADA durumlarını birleştirip ada olarak BED'e yazmak.
       İki model çalıştırılır:
         basit    : yayılım P(baz | durum)                   (tek baz)
         gelismis : yayılım P(baz_t | durum_t, baz_t-1)      (dinükleotit, CpG sinyali)
Yöntem: Olasılıklar logaritmayla toplanır (çarpım yerine toplam), böylece 40 milyon
       bazlık dizide sayılar sıfıra yuvarlanmaz. N blokları modelin dışında kalır:
       dizi N'lerde bölünür, her N dışı parça başlangıç olasılıklarıyla yeniden başlar.
Girdi: data/ham/chr21.fa.gz, results/uyeC/hmm_parametreleri.json,
       data/islenmis/chr21_N_bolgeleri.bed (N bölünmesini doğrulamak için),
       data/islenmis/chr21_cpgIslands.bed (yalnızca kaba karşılaştırma için)
Çıktı: results/hmm_adalari_basit.bed, results/hmm_adalari_gelismis.bed,
       results/uyeD/ altında ada tabloları, özet, süre ölçümleri, test sonucu

Çalıştırma (depo kök klasöründen):
    python scripts/viterbi_uyeD.py            # test + tüm kromozom
    python scripts/viterbi_uyeD.py --sadece-test
"""

import argparse
import gzip
import itertools
import json
import math
import os
import platform
import time
from datetime import datetime

import numpy as np
import pandas as pd

STATES = ["DISI", "ADA"]
BASES = "ACGT"


# ----------------------------------------------------------------------------- girdi
def parse_args():
    p = argparse.ArgumentParser(description="Viterbi ile CpG adası tahmini (Üye D)")
    p.add_argument("--fasta", default="data/ham/chr21.fa.gz")
    p.add_argument("--params", default="results/uyeC/hmm_parametreleri.json")
    p.add_argument("--n-bed", default="data/islenmis/chr21_N_bolgeleri.bed")
    p.add_argument("--ucsc-bed", default="data/islenmis/chr21_cpgIslands.bed")
    p.add_argument("--outdir", default="results")
    p.add_argument("--sadece-test", action="store_true", help="Yalnızca küçük doğrulama testlerini çalıştır")
    return p.parse_args()


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        return "".join(line.strip() for line in fh if not line.startswith(">")).upper()


def encode(seq):
    """A,C,G,T → 0..3; N ve diğer harfler → 4."""
    a = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    code = np.full(len(a), 4, dtype=np.int8)
    for i, b in enumerate(BASES):
        code[a == ord(b)] = i
    return code


def load_params(path):
    """Üye C'nin JSON'unu log-olasılık dizilerine çevirir."""
    with open(path) as f:
        P = json.load(f)
    ls = np.log([P["start_probs"][s] for s in STATES])
    lt = np.log([[P["transition_probs"][a][b] for b in STATES] for a in STATES])
    le = np.log([[P["emission_simple"][s][b] for b in BASES] for s in STATES])
    ld = np.log([[[P["emission_dinucleotide"][s][p][c] for c in BASES] for p in BASES] for s in STATES])
    return {"start": ls, "trans": lt, "emit": le, "dinuc": ld}


def segments(code):
    """N içermeyen ardışık parçalar: [(başlangıç, bitiş), ...], 0 tabanlı yarı açık."""
    ok = (code < 4).astype(np.int8)
    d = np.diff(np.concatenate(([0], ok, [0])))
    return list(zip(np.flatnonzero(d == 1).tolist(), np.flatnonzero(d == -1).tolist()))


# ----------------------------------------------------------------------------- Viterbi
def emission_logs(x, lp, model):
    """Her konum ve durum için log-yayılım; NumPy indekslemesiyle tek seferde (döngüsüz)."""
    if model == "basit":
        return lp["emit"][0][x], lp["emit"][1][x]
    e0 = np.empty(len(x))
    e1 = np.empty(len(x))
    e0[0], e1[0] = lp["emit"][0][x[0]], lp["emit"][1][x[0]]  # ilk bazın öncülü yok
    e0[1:] = lp["dinuc"][0][x[:-1], x[1:]]
    e1[1:] = lp["dinuc"][1][x[:-1], x[1:]]
    return e0, e1


def viterbi_segment(x, lp, model, blok=1_000_000):
    """İki durumlu log-uzay Viterbi. x: 0..3 kodlu baz dizisi (N içermez).
    Döner: durum yolu (uint8, 0=DISI 1=ADA) ve en iyi yolun log-olasılığı."""
    n = len(x)
    e0_all, e1_all = emission_logs(x, lp, model)
    t00, t01 = float(lp["trans"][0][0]), float(lp["trans"][0][1])
    t10, t11 = float(lp["trans"][1][0]), float(lp["trans"][1][1])
    bp0 = bytearray(n)  # bp0[i]: i. konumda DISI'ye gelinen önceki durum
    bp1 = bytearray(n)
    v0 = float(lp["start"][0]) + float(e0_all[0])
    v1 = float(lp["start"][1]) + float(e1_all[0])
    i = 1
    while i < n:
        j = min(n, i + blok)
        e0 = e0_all[i:j].tolist()
        e1 = e1_all[i:j].tolist()
        for k in range(j - i):
            a = v0 + t00
            b = v1 + t10
            if a >= b:
                n0 = a
            else:
                n0 = b
                bp0[i + k] = 1
            a = v0 + t01
            b = v1 + t11
            if a >= b:
                n1 = a
            else:
                n1 = b
                bp1[i + k] = 1
            v0 = n0 + e0[k]
            v1 = n1 + e1[k]
        i = j
    # geri izleme
    yol = bytearray(n)
    s = 0 if v0 >= v1 else 1
    best = v0 if s == 0 else v1
    for i in range(n - 1, 0, -1):
        yol[i] = s
        s = bp1[i] if s == 1 else bp0[i]
    yol[0] = s
    return np.frombuffer(bytes(yol), dtype=np.uint8), best


def path_logprob(x, yol, lp, model):
    """Verilen yolun log-olasılığı (testte kaba kuvvetle karşılaştırmak için)."""
    e0, e1 = emission_logs(np.asarray(x), lp, model)
    E = (e0, e1)
    t = lp["start"][yol[0]] + E[yol[0]][0]
    for i in range(1, len(x)):
        t += lp["trans"][yol[i - 1]][yol[i]] + E[yol[i]][i]
    return float(t)


def ada_araliklari(yol, offset):
    """Ardışık ADA (1) konumlarını [başlangıç, bitiş) aralıklarına çevirir."""
    d = np.diff(np.concatenate(([0], yol.astype(np.int8), [0])))
    bas = np.flatnonzero(d == 1) + offset
    bit = np.flatnonzero(d == -1) + offset
    return list(zip(bas.tolist(), bit.tolist()))


# ----------------------------------------------------------------------------- test
def dogrulama_testi(lp_gercek):
    """1) Elle hesaplanabilen 4 bazlık örnek; 2) rastgele kısa dizilerde tüm yolları
    tek tek deneyen kaba kuvvet ile karşılaştırma; 3) yapay CpG adası içeren dizi."""
    rapor = {}
    # 1) Elle hesaplanabilen örnek: yuvarlak sayılarla oyuncak parametreler
    oy = {
        "start": np.log([0.5, 0.5]),
        "trans": np.log([[0.9, 0.1], [0.2, 0.8]]),
        "emit": np.log([[0.4, 0.1, 0.1, 0.4], [0.1, 0.4, 0.4, 0.1]]),
        "dinuc": np.log(np.full((2, 4, 4), 0.25)),
    }
    x = np.array([BASES.index(c) for c in "AACG"])
    yol, skor = viterbi_segment(x, oy, "basit")
    # Elle: en iyi yol DISI-DISI-ADA-ADA = (0.5·0.4)·(0.9·0.4)·(0.1·0.4)·(0.8·0.4) = 0.0009216
    # (ikinci en iyi DISI-DISI-DISI-DISI = 0.000583; ADA-ADA-ADA-ADA = 0.00041)
    beklenen = (0.5 * 0.4) * (0.9 * 0.4) * (0.1 * 0.4) * (0.8 * 0.4)
    rapor["elle_ornek"] = {
        "dizi": "AACG",
        "bulunan_yol": "".join("A" if s else "D" for s in yol),
        "beklenen_yol": "DDAA",
        "bulunan_olasilik": math.exp(skor),
        "beklenen_olasilik": beklenen,
        "gecti": "".join("A" if s else "D" for s in yol) == "DDAA" and abs(math.exp(skor) - beklenen) < 1e-12,
    }
    # 2) Kaba kuvvet: 12 bazlık 200 rastgele dizi × iki model × gerçek parametreler
    rng = np.random.default_rng(21)
    hata = 0
    for model in ("basit", "gelismis"):
        for _ in range(200):
            x = rng.integers(0, 4, 12)
            yol, skor = viterbi_segment(x, lp_gercek, model)
            en_iyi = max(path_logprob(x, p, lp_gercek, model) for p in itertools.product((0, 1), repeat=12))
            if abs(en_iyi - skor) > 1e-9 or abs(path_logprob(x, yol, lp_gercek, model) - skor) > 1e-9:
                hata += 1
    rapor["kaba_kuvvet"] = {"dizi_sayisi": 400, "uzunluk": 12, "denenen_yol": 2 ** 12, "hatali": hata, "gecti": hata == 0}
    # 3) Yapay ada: 3 kb AT-zengin dizi + 1 kb CG-zengin dizi + 3 kb AT-zengin dizi
    disari = rng.choice(4, 3000, p=[0.3, 0.2, 0.2, 0.3])
    ada = np.array([BASES.index(c) for c in "CG" * 500])
    x = np.concatenate([disari, ada, rng.choice(4, 3000, p=[0.3, 0.2, 0.2, 0.3])])
    yol, _ = viterbi_segment(x, lp_gercek, "gelismis")
    ar = ada_araliklari(yol, 0)
    rapor["yapay_ada"] = {"gercek": [3000, 4000], "bulunan": ar,
                          "gecti": any(s <= 3050 and e >= 3950 for s, e in ar)}
    rapor["hepsi_gecti"] = all(rapor[k]["gecti"] for k in ("elle_ornek", "kaba_kuvvet", "yapay_ada"))
    return rapor


# ----------------------------------------------------------------------------- tüm kromozom
def ada_tablosu(araliklar, code, model):
    c = (code == 1).astype(np.int64)
    g = (code == 2).astype(np.int64)
    cg = np.zeros(len(code), dtype=np.int64)
    cg[:-1] = ((code[:-1] == 1) & (code[1:] == 2))
    cc, cgc, ccg = (np.concatenate(([0], np.cumsum(a))) for a in (c, g, cg))
    rows = []
    for s, e in araliklar:
        L = e - s
        nc, ng = int(cc[e] - cc[s]), int(cgc[e] - cgc[s])
        ncg = int(ccg[e - 1] - ccg[s]) if L > 1 else 0  # CpG'nin iki bazı da ada içinde
        oe = ncg * L / (nc * ng) if nc and ng else 0.0
        rows.append({"chrom": "chr21", "start": s, "end": e,
                     "name": f"hmm_{model}_CpG:{ncg}", "score": int(round(min(oe, 2.0) * 500)),
                     "length": L, "gc": round(100 * (nc + ng) / L, 2), "oe": round(oe, 3), "cpg": ncg})
    return pd.DataFrame(rows)


def ucsc_ozet(df, ucsc, L):
    m_h = np.zeros(L, dtype=bool)
    for s, e in zip(df["start"], df["end"]):
        m_h[s:e] = True
    m_u = np.zeros(L, dtype=bool)
    for s, e in zip(ucsc["start"], ucsc["end"]):
        m_u[s:e] = True
    kes = int(np.sum(m_h & m_u))
    yak = int(sum(m_h[s:e].any() for s, e in zip(ucsc["start"], ucsc["end"])))
    return {"ucsc_ada": len(ucsc), "ucsc_yakalanan_ada": yak, "hmm_ada": len(df),
            "hmm_bp": int(m_h.sum()), "ucsc_bp": int(m_u.sum()), "kesisim_bp": kes,
            "baz_duyarlilik": round(kes / m_u.sum(), 4), "baz_kesinlik": round(kes / max(1, m_h.sum()), 4),
            "not": "Ayrıntılı değerlendirme Üye E'nindir; bu yalnızca kaba bir kontroldür."}


def naive_viterbi(x, lp, model, n_max):
    """Hız karşılaştırması için: emisyonu her adımda sözlük/indeksle hesaplayan,
    liste-liste yapılı düz uygulama (ilk n_max baz)."""
    x = x[:n_max].tolist()
    S = range(2)
    V = [lp["start"][s] + lp["emit"][s][x[0]] for s in S]
    bp = []
    for i in range(1, len(x)):
        yeni, b = [], []
        for s in S:
            adaylar = [V[r] + lp["trans"][r][s] for r in S]
            r = int(np.argmax(adaylar))
            e = lp["emit"][s][x[i]] if model == "basit" else lp["dinuc"][s][x[i - 1]][x[i]]
            yeni.append(adaylar[r] + e)
            b.append(r)
        V = yeni
        bp.append(b)
    return V


def main():
    args = parse_args()
    out_d = os.path.join(args.outdir, "uyeD")
    os.makedirs(out_d, exist_ok=True)
    lp = load_params(args.params)

    t0 = time.perf_counter()
    test = dogrulama_testi(lp)
    test["sure_sn"] = round(time.perf_counter() - t0, 2)
    with open(os.path.join(out_d, "viterbi_test.json"), "w") as f:
        json.dump(test, f, indent=2, ensure_ascii=False)
    print("Test:", json.dumps({k: v["gecti"] for k, v in test.items() if isinstance(v, dict)}, ensure_ascii=False))
    if not test["hepsi_gecti"]:
        raise SystemExit("Doğrulama testi geçmedi; tüm kromozom çalıştırılmadı.")
    if args.sadece_test:
        return

    t0 = time.perf_counter()
    seq = read_fasta(args.fasta)
    code = encode(seq)
    L = len(code)
    segs = segments(code)
    sure = {"okuma_kodlama_sn": round(time.perf_counter() - t0, 2)}

    # N bölünmesinin veri hazırlığındaki N BED'iyle tutarlı olduğunu kontrol et
    nbed = pd.read_csv(args.n_bed, sep="\t", header=None, usecols=[1, 2], names=["start", "end"])
    n_from_segs = []
    prev = 0
    for s, e in segs:
        if s > prev:
            n_from_segs.append((prev, s))
        prev = e
    if prev < L:
        n_from_segs.append((prev, L))
    n_tutarli = n_from_segs == list(zip(nbed["start"].tolist(), nbed["end"].tolist()))
    print(f"Dizi {L:,} bp; N dışı parça: {len(segs)}; N blokları BED ile aynı: {n_tutarli}")

    ucsc = pd.read_csv(args.ucsc_bed, sep="\t", header=None, usecols=[1, 2], names=["start", "end"])
    ozet = {"uye": "Rumeysa Şimşek (UyeD)", "dizi_uzunlugu": L, "n_disi_parca": len(segs),
            "n_bloklari_bed_ile_ayni": n_tutarli, "parametreler": args.params, "modeller": {}}

    for model in ("basit", "gelismis"):
        t0 = time.perf_counter()
        araliklar, toplam_log = [], 0.0
        for s, e in segs:
            yol, best = viterbi_segment(code[s:e], lp, model)
            araliklar += ada_araliklari(yol, s)
            toplam_log += best
        sure[f"viterbi_{model}_sn"] = round(time.perf_counter() - t0, 1)
        df = ada_tablosu(araliklar, code, model)
        df[["chrom", "start", "end", "name", "score"]].to_csv(
            os.path.join(args.outdir, f"hmm_adalari_{model}.bed"), sep="\t", header=False, index=False)
        df.to_csv(os.path.join(out_d, f"hmm_adalari_{model}.csv"), index=False)
        ozet["modeller"][model] = {
            "ada_sayisi": len(df),
            "toplam_bp": int(df["length"].sum()),
            "medyan_uzunluk": float(df["length"].median()),
            "en_uzun": int(df["length"].max()),
            "200bp_ve_ustu": int((df["length"] >= 200).sum()),
            "medyan_gc": float(df["gc"].median()),
            "medyan_oe": float(df["oe"].median()),
            "en_iyi_yol_log_olasilik": toplam_log,
            "ucsc_karsilastirma": ucsc_ozet(df, ucsc, L),
        }
        print(model, json.dumps(ozet["modeller"][model], ensure_ascii=False))

    # Hız karşılaştırması: düz uygulama vs. bu uygulama, en uzun N dışı parçanın ilk 200.000 bazında
    s, e = max(segs, key=lambda r: r[1] - r[0])
    x = code[s:min(e, s + 200_000)]
    t0 = time.perf_counter(); naive_viterbi(x, lp, "gelismis", 200_000); t_naive = time.perf_counter() - t0
    t0 = time.perf_counter(); viterbi_segment(x, lp, "gelismis"); t_hizli = time.perf_counter() - t0
    sure["hiz_karsilastirma_200kb"] = {"duz_uygulama_sn": round(t_naive, 2), "bu_uygulama_sn": round(t_hizli, 2),
                                       "hizlanma_kat": round(t_naive / t_hizli, 1)}
    ozet["sure"] = sure
    ozet["tarih"] = datetime.now().strftime("%Y-%m-%d %H:%M")
    with open(os.path.join(out_d, "ozet.json"), "w") as f:
        json.dump(ozet, f, indent=2, ensure_ascii=False)
    with open(os.path.join(out_d, "yazilim_surumleri.json"), "w") as f:
        json.dump({"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                   "islemci": platform.processor() or platform.machine()}, f, indent=2)
    print("Süre:", json.dumps(sure, ensure_ascii=False))


if __name__ == "__main__":
    main()
