# Üye D – İlerleme Notu

**Rol:** Viterbi algoritması, hız iyileştirmesi ve BED çıktısı
**Üye:** Rumeysa Şimşek
**Kapsam:** Tüm chr21 (hg38) · 46.709.983 bp · 51 N dışı parça

## Yapılanlar

1. **Parametreler:** Üye C'nin `results/uyeC/hmm_parametreleri.json` dosyası okunup başlangıç, geçiş, basit yayılım ve dinükleotit yayılım olasılıkları logaritmaya çevrildi.
2. **Log-uzay Viterbi:** Olasılıklar çarpılmak yerine logaritmaları toplanıyor; 40 milyon bazlık dizide olasılıklar sıfıra yuvarlanmıyor.
3. **İki model:**
   - *Basit:* yayılım P(baz | durum).
   - *Gelişmiş:* yayılım P(baz_t | durum_t, baz_t−1); parçanın ilk bazında basit yayılım kullanılır.
4. **N blokları:** Dizi N'lerde bölündü (51 parça); her parçada Viterbi başlangıç olasılıklarıyla yeniden başlıyor. Bulunan N blokları veri hazırlığındaki `chr21_N_bolgeleri.bed` ile birebir aynı.
5. **BED:** Ardışık ADA durumları tek ada olarak birleştirilip 0 tabanlı, yarı açık koordinatlarla yazıldı (`chrom, start, end, name, score`; score = o/e × 500, en fazla 1000).
6. **Doğrulama** (`results/uyeD/viterbi_test.json`):
   - *Elle hesaplanabilen örnek:* 4 bazlık "AACG" dizisi ve yuvarlak sayılı oyuncak parametrelerle en iyi yol elle DISI-DISI-ADA-ADA, olasılığı (0,5·0,4)·(0,9·0,4)·(0,1·0,4)·(0,8·0,4) = 0,0009216 bulundu; betik aynı yolu ve olasılığı verdi.
   - *Kaba kuvvet:* 12 bazlık 400 rastgele dizide (iki model, gerçek parametreler) 4.096 olası yolun hepsi tek tek denendi; Viterbi her seferinde en iyi yolu buldu.
   - *Yapay ada:* AT-zengin dizinin ortasına konan 1 kb CG-zengin parça doğru yerde ada olarak bulundu.
   - *Bağımsız uygulama:* Sözlüklerle ayrıca yazılmış ikinci bir Viterbi, kromozomun 500 kb'lık bir parçasında iki modelde de aynı adaları verdi.
   - BED'ler sıralı ve çakışmasız; hiçbir ada N bloğuyla kesişmiyor; birleşmeden kalmış bitişik ada yok.
7. **Süre:** Basit model 8,2 sn, gelişmiş model 9,3 sn (tüm kromozom; ayrıntı `calisma_suresi_notu.md`).

## İlk sonuçlar

| | Basit | Gelişmiş |
|---|---|---|
| Ada sayısı | 3.953 | 4.158 |
| ≥ 200 bp | 3.112 | 2.924 |
| Medyan uzunluk | 408 bp | 298 bp |
| Medyan GC / o/e | %63,4 / 0,37 | %64,4 / 0,50 |
| Yakalanan UCSC adası | 436 / 446 | 445 / 446 |
| Klasik ölçütleri (GC > %50, o/e > 0,6, ≥ 200 bp) sağlayan ada | 480 | 839 |

- Gelişmiş model CpG sinyalini (C'den sonra G gelme olasılığı) kullandığı için UCSC adalarının neredeyse hepsini yakalıyor ve bulduğu adaların o/e değeri daha yüksek.
- İki model de UCSC'den çok fazla ada buluyor. Bu adaların çoğunun GC oranı yüksek ama o/e değeri düşük; yani model "GC'ce zengin bölge" ile "CpG adası"nı tam ayıramıyor. Tekrar bölgeleri bunun yalnızca bir kısmını açıklıyor (ada bazlarının yaklaşık %22–24'ü tekrar).
- Bu sonuç raporda tartışılabilir: parametreler 446 adanın toplamından kestirildiği için ada durumu "ortalama ada"yı temsil ediyor; kısa ve zayıf GC'li bölgeler de bu duruma kolayca girebiliyor.

## Sonraki adımlar

- BED dosyalarını Üye E'ye iletmek (duyarlılık, kesinlik, TSS yakınlığı).
- Kısa adaları ayıklayan bir son filtre (ör. ≥ 200 bp ve o/e > 0,6) denemek ve etkisini Üye E ile birlikte ölçmek.
- Kod incelemesi: Üye C'nin parametre betiğini incelemek.
