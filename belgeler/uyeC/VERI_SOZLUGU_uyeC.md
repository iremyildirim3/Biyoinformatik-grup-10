# Veri Sözlüğü – Üye C (Nida Koşmat) katkıları

| Dosya | Kaynak / türetim | Tarih | Boyut | Sütunlar / anlam | Notlar |
|-------|------------------|-------|-------|------------------|--------|
| data/ham/chr21.fa.gz | UCSC hg38 (Üye A) | 05.12.2026 | 46.709.983 bp | FASTA | N bazları sayılmaz |
| data/islenmis/chr21_cpgIslands.bed | UCSC cpgIslandExt (Üye A) | 05.12.2026 | 446 satır | chrom, start, end, name | Etiket kaynağı; 0 tabanlı, yarı açık |
| data/islenmis/chr21_bolgeler_5.bed | Veri hazırlığı (Üye A) | 05.12.2026 | 5 satır | chrom, start, end, name, score | Yalnızca bölge karşılaştırması |
| results/uyeC/hmm_parametreleri.json | Bu betik | 06.12.2026 | – | start_probs, transition_probs, transition_counts, emission_simple(_counts), emission_dinucleotide, P_G_given_C | Viterbi girdisi; durumlar DISI, ADA |
| results/uyeC/gecis_sayimlari.csv | Bu betik | 06.12.2026 | 2×2 | from_DISI/ADA × to_DISI/ADA, ham sayım | N'ye komşu geçişler hariç |
| results/uyeC/gecis_olasiliklari.csv | Bu betik | 06.12.2026 | 2×2 | aynı, satır toplamı 1 | Pseudocount = 1 |
| results/uyeC/emisyon_basit_sayim.csv | Bu betik | 06.12.2026 | 2×4 | DISI/ADA × A,C,G,T, ham sayım | |
| results/uyeC/emisyon_basit.csv | Bu betik | 06.12.2026 | 2×4 | aynı, satır toplamı 1 | |
| results/uyeC/emisyon_dinukleotit.csv | Bu betik | 06.12.2026 | 32 satır | state, prev, curr, count, prob | prob = P(curr \| state, prev) |
| results/uyeC/bolge_karsilastirma.json | Bu betik | 06.12.2026 | – | parametrelerin Bölge 3 ve tüm kromozom değerleri | Tartışma için |
| results/uyeC/ozet.json | Bu betik | 06.12.2026 | – | özet metrikler | |
| results/uyeC/yazilim_surumleri.json | Bu betik | 06.12.2026 | – | python, numpy, pandas | |

**Parametreler:**
- Durumlar: DISI (0, ada dışı), ADA (1)
- Pseudocount: 1 (tüm hücrelere)
- Dinükleotit: P(baz_t | durum_t, baz_t-1)
- Başlangıç: A/C/G/T bazları içindeki durum oranı
