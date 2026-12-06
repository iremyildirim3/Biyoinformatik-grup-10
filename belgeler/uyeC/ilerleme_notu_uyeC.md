# Üye C – İlerleme Notu (Ara Kontrol 06.12.2026)

**Rol:** HMM parametreleri (geçiş ve yayılım olasılıklarının sayımla tahmini)
**Üye:** Nida Koşmat
**Kapsam:** Tüm chr21 (hg38) · 46.709.983 bp, bunun 40.088.619'u A/C/G/T · N bazları sayılmadı

## Yapılanlar

1. **Veri:** Veri hazırlığından (Üye A) `data/ham/chr21.fa.gz` ve UCSC adaları (`chr21_cpgIslands.bed`, **446 ada**) alındı.
2. **Etiketleme:** Her baz bir UCSC adasının içindeyse ADA (1), değilse ADA_DISI (0) olarak işaretlendi. N bazları ve bir N'ye komşu geçişler sayımlara katılmadı.
   - ADA bazı: **348.484** (A/C/G/T bazlarının %0,87'si); ADA_DISI: 39.740.135
3. **Geçiş olasılıkları** (pseudocount = 1):
   - DISI → DISI ≈ 0,999989 · DISI → ADA ≈ 1,12 × 10⁻⁵
   - ADA → ADA ≈ 0,99872 · ADA → DISI ≈ 1,28 × 10⁻³
   - 446 adaya giriş ve 446 çıkış sayıldı (ada sayısına eşit); ortalama ada uzunluğu ≈ 1 / 0,00128 ≈ 780 bp.
4. **Başlangıç olasılıkları:** DISI ≈ 0,9913 · ADA ≈ 0,0087 (A/C/G/T bazları içindeki durum oranı).
5. **Basit yayılım** (tek baz):
   - DISI: A 0,296 · C 0,203 · G 0,204 · T 0,297 (GC ≈ %40,7)
   - ADA: A 0,145 · C 0,350 · G 0,344 · T 0,160 (GC ≈ %69,5)
6. **Dinükleotit yayılım** (önceki baza koşullu), CpG sinyali burada:
   - P(G | C, DISI) ≈ **0,053** · P(G | C, ADA) ≈ **0,294** (≈ 5,6 kat)
   - Basit yayılım yalnızca GC zenginliğini görür; dinükleotit yayılım CpG'nin ada dışında baskılanmasını da modele katar.
7. **Pseudocount gerekçesi:** Viterbi olasılıkların logaritmasıyla çalışır; sıfır olasılık log(0) = −∞ verir ve o yolu tamamen kapatır. Her hücreye 1 eklemek sıfırları önler. En küçük sayım 446 (ada girişi), yayılım sayımlarında ise en az 4.182 olduğu için 1 eklemek olasılıkları en fazla binde 2–3 oranında değiştirir.
8. **Çıktılar** (hepsi `scripts/hmm_parametre_tahmini_uyeC.py` ile üretilir):
   - `results/uyeC/hmm_parametreleri.json`: Viterbi (Üye D) için tam parametre seti ve ham sayımlar
   - `gecis_*.csv`, `emisyon_*.csv`, `ozet.json`, `bolge_karsilastirma.json`, `yazilim_surumleri.json`
9. **Doğrulama:**
   - ADA bazı = 446 UCSC adasının uzunluk toplamı (348.484).
   - Her olasılık satırının toplamı 1.
   - Betik ilk olarak yalnızca Bölge 3'te yazılmıştı; aynı betik Bölge 3'e uygulandığında o sürümün sayıları birebir yeniden elde edildi (`bolge_karsilastirma.json`).

## Neden tüm kromozom?

Parametreler önce yalnızca Bölge 3'ten (19 ada) kestirilmişti. Bölge 3 ada bakımından fakir olduğu için bu sürüm ada dışı → ada geçişini **4,5 kat** düşük (2,5 × 10⁻⁶), ada dışı P(G|C) değerini de 0,038 buluyordu. Viterbi tüm kromozomda çalışacağı için parametreler de tüm kromozomdan kestirildi. Bölge farkı raporda "parametreler hangi veriden öğrenildi?" tartışması için kullanılabilir.

## Sonraki adımlar

- Parametreleri Üye D'ye iletmek (JSON biçimi Viterbi koduyla birlikte kesinleştirilecek).
- Kromozomun bir kısmıyla eğitip kalanında test etmek; eğitim ve değerlendirme aynı UCSC setini kullanırsa sonuç iyimser çıkar.
- İsteğe bağlı: bu parametreleri Baum-Welch için başlangıç noktası olarak kullanmak.
- Kod incelemesi: Üye B veya D'nin betiğini incelemek.

## Notlar

- Ham veriye dokunulmadı; etiketleme ve sayımlar kodla yapıldı.
- Pseudocount = 1 tüm geçiş, yayılım ve başlangıç hücrelerine eklendi.
