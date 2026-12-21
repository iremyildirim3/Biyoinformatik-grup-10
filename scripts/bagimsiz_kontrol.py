"""Grup 10 veri hazırlığının bağımsız kontrolü.
Defterin kodunu KULLANMADAN, ham dosyalardan her şeyi farklı yöntemlerle yeniden hesaplar
ve çıktılarla karşılaştırır.
Kullanım: python scripts/bagimsiz_kontrol.py <klasör>
  <klasör>: depo kökü ya da Grup10_ciktilar.zip'in açıldığı klasör.
"""
import glob
import sys, os, gzip, re, json, hashlib, csv, random
import numpy as np, pandas as pd

K = sys.argv[1]
sonuc = []
def kontrol(ad, kosul, ayrinti=""):
    sonuc.append((ad, bool(kosul), ayrinti))
    print(("✔" if kosul else "✘"), ad, ("— " + ayrinti if ayrinti else ""))

def md5(yol):
    return hashlib.md5(open(yol, "rb").read()).hexdigest()

# ---------- 1. Ham dosyalar ----------
kontrol("chr21.fa.gz MD5", md5(f"{K}/data/ham/chr21.fa.gz") == "184df2bd9b812b6e6b6da16c6021369e")
kontrol("cpgIslandExt MD5", md5(f"{K}/data/ham/cpgIslandExt.txt.gz") == "17da03fd8be6e33d2c09228df677a0f8")

satirlar = gzip.open(f"{K}/data/ham/chr21.fa.gz", "rt").read().split("\n")
baslik = satirlar[0]
ham = "".join(s.strip() for s in satirlar[1:])
S = ham.upper()
kontrol("Başlık >chr21", baslik.strip() == ">chr21", baslik)
kontrol("Uzunluk 46.709.983", len(S) == 46709983, f"{len(S):,}")
harfler = set(S)
kontrol("Yalnız ACGTN harfleri", harfler <= set("ACGTN"), "".join(sorted(harfler)))
say = {b: S.count(b) for b in "ACGTN"}
acgt = sum(say[b] for b in "ACGT")
kontrol("N = 6.621.364", say["N"] == 6621364, f"{say['N']:,}")
kontrol("ACGT = 40.088.619", acgt == 40088619, f"{acgt:,}")
kucuk = sum(1 for c in ham if c in "acgt")
kontrol("Küçük harf oranı ~%51,7", abs(100 * kucuk / acgt - 51.7) < 0.05, f"%{100*kucuk/acgt:.2f}")

# ---------- 2. N blokları (regex ile) ----------
nblok = [(m.start(), m.end()) for m in re.finditer(r"N+", S)]
kontrol("N blok sayısı 52", len(nblok) == 52, str(len(nblok)))
nbed = pd.read_csv(f"{K}/data/islenmis/chr21_N_bolgeleri.bed", sep="\t", header=None)
kontrol("N BED regex ile aynı", list(zip(nbed[1], nbed[2])) == nblok)
if os.path.exists(f"{K}/data/islenmis/chr21_N_disi_bolgeler.bed"):
    acik = pd.read_csv(f"{K}/data/islenmis/chr21_N_disi_bolgeler.bed", sep="\t", header=None)
    acik_bekle = [(m.start(), m.end()) for m in re.finditer(r"[ACGT]+", S)]
    kontrol("N dışı BED regex ile aynı", list(zip(acik[1], acik[2])) == acik_bekle)
kontrol("En uzun N bloğu 0–5.010.000", max(nblok, key=lambda x: x[1]-x[0]) == (0, 5010000))

# ---------- 3. Bileşim ----------
cg = len(re.findall(r"(?=CG)", S))
gc = 100 * (say["C"] + say["G"]) / acgt
oe = cg * acgt / (say["C"] * say["G"])
kontrol("CpG sayısı 462.299", cg == 462299, f"{cg:,}")
kontrol("GC %40,94", round(gc, 2) == 40.94, f"{gc:.4f}")
kontrol("CpG o/e 0,275", round(oe, 3) == 0.275, f"{oe:.5f}")
bo = pd.read_csv(f"{K}/results/hazirlik/chr21_bilesim_ozeti.csv")
print("   (bileşim özeti dosyası sütunları:", list(bo.columns)[:6], ")")

# Dinükleotit: bağımsız sayım (bytes ile)
din = pd.read_csv(f"{K}/results/hazirlik/chr21_dinukleotit.csv")
tek = {b: say[b] / acgt for b in "ACGT"}
ciftler = {}
for a in "ACGT":
    for b in "ACGT":
        ciftler[a+b] = len(re.findall(f"(?={a}{b})", S))
top = sum(ciftler.values())
uyum = True
for _, r in din.iterrows():
    g = ciftler[r["dinukleotit"]]
    oe_d = g / (tek[r["dinukleotit"][0]] * tek[r["dinukleotit"][1]] * top)
    if g != r["gozlenen"] or abs(oe_d - r["gozlenen_beklenen"]) > 1e-3:
        uyum = False; print("   fark:", r["dinukleotit"], g, r["gozlenen"], oe_d, r["gozlenen_beklenen"])
kontrol("16 dinükleotit tablosu bağımsız sayımla aynı", uyum)
kontrol("En düşük o/e CG", din.sort_values("gozlenen_beklenen").iloc[0]["dinukleotit"] == "CG")

# ---------- 4. Bölgeler ----------
bb = pd.read_csv(f"{K}/data/islenmis/chr21_bolgeler_5.bed", sep="\t", header=None)
sinir = list(zip(bb[1], bb[2]))
kontrol("Bölgeler 0'dan başlayıp uca kadar, boşluksuz",
        sinir[0][0] == 0 and sinir[-1][1] == len(S) and all(sinir[i][1] == sinir[i+1][0] for i in range(4)))
nd = [sum(S[s:e].count(b) for b in "ACGT") for s, e in sinir]
kontrol("Her bölgenin N dışı bazı ~eşit (fark ≤ 1)", max(nd) - min(nd) <= 1, str(nd))
kontrol("Bölge N dışı toplamı = 40.088.619", sum(nd) == acgt)
fa_uyum = True
for i, (s, e) in enumerate(sinir):
    ad = bb[3][i]
    t = gzip.open(f"{K}/data/islenmis/chr21_{ad}.fa.gz", "rt").read().split("\n")
    dizi = "".join(x.strip() for x in t[1:])
    if dizi.upper() != S[s:e]:
        fa_uyum = False; print("   FASTA farkı:", ad)
    if str(s) not in t[0] or str(e) not in t[0]:
        print("   başlıkta koordinat yok:", ad, t[0])
kontrol("5 bölge FASTA'sı ham diziyle birebir aynı", fa_uyum)
bo2 = pd.read_csv(f"{K}/results/hazirlik/chr21_bolge_ozeti.csv")
ok = True
for i, (s, e) in enumerate(sinir):
    p = S[s:e]; c, g = p.count("C"), p.count("G"); a = sum(p.count(b) for b in "ACGT")
    k = len(re.findall(r"(?=CG)", p))
    r = bo2.iloc[i]
    if abs(r["GC_yuzde"] - round(100*(c+g)/a, 2)) > 0.006 or abs(r["CpG_oe"] - k*a/(c*g)) > 6e-5 or r["CpG_sayisi"] != k:
        ok = False; print("   bölge özeti farkı:", r.to_dict())
kontrol("Bölge özeti (GC, CpG, o/e) bağımsız hesapla aynı", ok)

# ---------- 5. Filtre akış ----------
fa = pd.read_csv(f"{K}/results/hazirlik/filtre_akis_tablosu.csv")
kontrol("Filtre akış: 46.709.983 → 40.088.619",
        fa.iloc[0, 1] == len(S) and fa.iloc[-1, 1] == acgt, str(fa.iloc[:, 1].tolist()))

# ---------- 6. CpG adaları ----------
kol = ["bin","chrom","chromStart","chromEnd","name","length","cpgNum","gcNum","perCpg","perGc","obsExp"]
tum = pd.read_csv(f"{K}/data/ham/cpgIslandExt.txt.gz", sep="\t", header=None, names=kol)
c21 = tum[tum.chrom == "chr21"].sort_values("chromStart").reset_index(drop=True)
kontrol("Tüm genomda 32.038 ada", len(tum) == 32038, f"{len(tum):,}")
kontrol("chr21'de 446 ada", len(c21) == 446)
bed = pd.read_csv(f"{K}/data/islenmis/chr21_cpgIslands.bed", sep="\t", header=None)
kontrol("Ada BED koordinatları ham tabloyla aynı",
        list(zip(bed[1], bed[2])) == list(zip(c21.chromStart, c21.chromEnd)))
ns = [len(S[s:e]) - S[s:e].count("N") for s, e in zip(c21.chromStart, c21.chromEnd)]
kontrol("Hiçbir ada N içermiyor", all(len(S[s:e].replace("N", "")) == e - s for s, e in zip(c21.chromStart, c21.chromEnd)))
# kendi sayımımız ≥ UCSC
kendi = [len(re.findall(r"(?=CG)", S[s:e])) for s, e in zip(c21.chromStart, c21.chromEnd)]
esit = np.mean(np.array(kendi) == c21.cpgNum.values) * 100
kontrol("Kendi CpG sayımız her adada ≥ UCSC", all(k >= u for k, u in zip(kendi, c21.cpgNum)),
        f"birebir aynı: %{esit:.1f}")
# bölge atama (orta nokta)
top_bolge = 0; atama_ok = True
for i, (s, e) in enumerate(sinir):
    ad = bb[3][i]
    bb_i = pd.read_csv(f"{K}/data/islenmis/chr21_cpgIslands_{ad}.bed", sep="\t", header=None)
    orta = (c21.chromStart + c21.chromEnd) // 2
    bekle = c21[(orta >= s) & (orta < e)]
    if list(zip(bb_i[1], bb_i[2])) != list(zip(bekle.chromStart, bekle.chromEnd)): atama_ok = False
    top_bolge += len(bb_i)
kontrol("Üye BED'leri orta noktaya göre doğru", atama_ok)
kontrol("Üye BED'leri toplamı 446", top_bolge == 446, str(top_bolge))
kesen = sum(any(s < b < e for b in [x[0] for x in sinir[1:]]) for s, e in zip(c21.chromStart, c21.chromEnd))
kontrol("Sınır kesen ada yok", kesen == 0)
csvd = pd.read_csv(f"{K}/results/hazirlik/chr21_cpg_adalari.csv")
kontrol("Ada CSV'si 446 satır ve UCSC sütunları aynı",
        len(csvd) == 446 and (csvd.obsExp.values == c21.obsExp.values).all() and (csvd.cpgNum.values == c21.cpgNum.values).all())
oz = pd.read_csv(f"{K}/results/hazirlik/chr21_bolge_cpg_ozeti.csv")
kontrol("Bölge ada sayıları 105/8/19/67/247", oz.ada_sayisi.tolist() == [105, 8, 19, 67, 247], str(oz.ada_sayisi.tolist()))
kontrol("Ortanca ada uzunluğu 476", c21.length.median() == 476, str(c21.length.median()))

# ---------- 7. Bölge 1 QC ----------
s1, e1 = sinir[0]
P = S[s1:e1]
qc = dict(csv.reader(open(f"{K}/results/hazirlik/bolge1_UyeA_QC.csv")))
n1 = P.count("N"); a1 = len(P) - n1
kontrol("QC: N dışı baz", qc["N dışı baz (ACGT)"].replace(",", "") == str(a1), qc["N dışı baz (ACGT)"])
kontrol("QC: N koşusu", qc["N baz / N koşusu"].split("/")[1].strip() == str(len(re.findall("N+", P))), qc["N baz / N koşusu"])
kontrol("QC: CpG o/e", qc["CpG o/e"] == f"{len(re.findall('(?=CG)', P)) * a1 / (P.count('C') * P.count('G')):.3f}", qc["CpG o/e"])
kontrol("QC: UCSC adası 105", qc["UCSC adası"] == "105")

# ---------- 8. Kayan pencere (döngüyle, rastgele örnek + tüm sayımlar) ----------
pen = pd.read_csv(f"{K}/results/hazirlik/bolge1_UyeA_kayan_pencere_200_50.tsv.gz", sep="\t")
bek_n = (len(P) - 200) // 50 + 1
kontrol("Pencere sayısı 291.575", len(pen) == bek_n == 291575, f"{len(pen):,}")
kontrol("İlk pencere 0–200, adım 50", pen.start[0] == 0 and pen.end[0] == 200 and pen.start[1] == 50)
random.seed(1)
idx = random.sample(range(len(pen)), 2000)
hata = 0
for i in idx:
    w = S[pen.start[i]:pen.end[i]]
    nN = w.count("N")
    if nN:
        if not (pd.isna(pen.GC_yuzde[i]) and pen.N[i] == nN): hata += 1
        continue
    c, g = w.count("C"), w.count("G"); k = len(re.findall("(?=CG)", w))
    if abs(pen.GC_yuzde[i] - round(100*(c+g)/200, 2)) > 0.006 or pen.CpG_sayisi[i] != k: hata += 1
    if c and g and abs(pen.CpG_oe[i] - round(k*200/(c*g), 4)) > 6e-5: hata += 1
kontrol("2000 rastgele pencere döngüyle yeniden hesaplandı", hata == 0, f"hata: {hata}")
temiz = pen.N == 0
kontrol("N içermeyen pencere 160.192", int(temiz.sum()) == 160192, f"{int(temiz.sum()):,}")
gecen = (pen.GC_yuzde > 50) & (pen.CpG_oe > 0.6)
kontrol("Eşiği geçen 4.262", int(gecen.sum()) == 4262 and (gecen == pen.esik_gecti).all(), f"{int(gecen.sum()):,}")

# ---------- 9. Belgeler ----------
soz_yol = next(y for y in (f"{K}/VERI_SOZLUGU.md", f"{K}/belgeler_hazirlik/VERI_SOZLUGU.md") if os.path.exists(y))
soz = open(soz_yol).read()
# üyelerin kendi veri sözlükleri de belgedir (belgeler/uyeX/VERI_SOZLUGU_uyeX.md)
for y in sorted(glob.glob(f"{K}/belgeler/uye*/VERI_SOZLUGU_*.md")):
    soz += "\n" + open(y).read()
eksik = []
for kok, _, dosyalar in [x for x in os.walk(K) if os.path.relpath(x[0], K).split(os.sep)[0] in ("data", "results")]:
    for d in dosyalar:
        if d.endswith((".md",)) or "INDIRME" in d or d == "yazilim_surumleri.json": continue
        if d not in soz and not re.search(r"bolge\{1-5\}|cpgIslands_bolge", soz) is None:
            if d not in soz: eksik.append(d)
eksik = [d for d in eksik if not re.match(r"chr21_(bolge\d_Uye\w|cpgIslands_bolge\d_Uye\w)", d)]
kontrol("Veri sözlüğü tüm dosyaları anlatıyor", not eksik, "eksik: " + ", ".join(sorted(eksik)) if eksik else "")
ib = json.load(open(f"{K}/data/ham/INDIRME_BILGISI.json"))
kontrol("İndirme kaydı ilk tarih + MD5 eşleşmesi", ib["indirme_tarihi"] == "2026-12-05 18:35" and ib["md5_ilk_indirmeyle_ayni"])

print(f"\nTOPLAM: {sum(s for _, s, _ in sonuc)}/{len(sonuc)} kontrol geçti")
