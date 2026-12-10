# Veri Sözlüğü – Üye D (Rumeysa Şimşek) katkıları

| Dosya | Kaynak / türetim | Boyut | Sütunlar / anlam | Notlar |
|-------|------------------|-------|------------------|--------|
| data/ham/chr21.fa.gz | UCSC hg38 (Üye A) | 46.709.983 bp | FASTA | N'lerde bölünür |
| data/islenmis/chr21_N_bolgeleri.bed | Veri hazırlığı (Üye A) | 52 satır | chrom, start, end | N bölünmesinin doğrulanması |
| data/islenmis/chr21_cpgIslands.bed | UCSC cpgIslandExt (Üye A) | 446 satır | chrom, start, end, name | Yalnızca kaba karşılaştırma |
| results/uyeC/hmm_parametreleri.json | Üye C | – | start_probs, transition_probs, emission_simple, emission_dinucleotide | Viterbi girdisi |
| results/hmm_adalari_basit.bed | Bu betik, basit model | 3.953 satır | chrom, start, end, name, score | 0 tabanlı, yarı açık; score = o/e × 500 (≤ 1000) |
| results/hmm_adalari_gelismis.bed | Bu betik, dinükleotit model | 4.158 satır | aynı | aynı |
| results/uyeD/hmm_adalari_basit.csv | Bu betik | 3.953 satır | + length (bp), gc (%), oe, cpg | cpg: iki bazı da ada içinde olan CpG sayısı |
| results/uyeD/hmm_adalari_gelismis.csv | Bu betik | 4.158 satır | aynı | |
| results/uyeD/viterbi_test.json | Bu betik | – | elle örnek, kaba kuvvet, yapay ada sonuçları | Testler geçmezse tüm kromozom çalışmaz |
| results/uyeD/ozet.json | Bu betik | – | ada sayıları, uzunluklar, kaba UCSC karşılaştırması, süreler | |
| results/uyeD/yazilim_surumleri.json | Bu betik | – | python, numpy, pandas, işlemci | |

**Model:** Durumlar DISI (0) ve ADA (1). Gelişmiş modelde yayılım P(baz_t | durum_t, baz_t−1); her N dışı parçanın ilk bazında basit yayılım kullanılır.
