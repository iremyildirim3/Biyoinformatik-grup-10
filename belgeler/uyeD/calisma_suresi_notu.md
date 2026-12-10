# Çalışma süresi notu – Viterbi (Üye D)

Ölçümler `scripts/viterbi_uyeD.py` içinde `time.perf_counter()` ile alınır ve `results/uyeD/ozet.json` dosyasına yazılır. Değerler tek çekirdek, Python 3.13 içindir; başka bilgisayarda süreler farklı çıkar.

| Adım | Süre |
|---|---|
| FASTA okuma ve kodlama (46,7 Mb) | 0,96 sn |
| Viterbi, basit model (40,1 milyon baz) | 8,2 sn |
| Viterbi, gelişmiş model | 9,3 sn |
| Doğrulama testleri (kaba kuvvet dahil) | ~8 sn |

## Hız iyileştirmeleri

1. **Log-olasılıklar:** Çarpım yerine toplama; hem taşmayı (sıfıra yuvarlanma) önler hem de toplama çarpmadan ucuzdur.
2. **Yayılımları önceden hesaplama (NumPy):** Her konumun iki durum için log-yayılımı, döngüye girmeden önce NumPy indekslemesiyle tek seferde hesaplanır (`emission_logs`). Döngünün içinde tablo araması yapılmaz.
3. **İki durum için açık yazılmış döngü:** Durumlar üzerinde iç döngü ve `argmax` yerine iki karşılaştırma; değişkenler yerel `float`.
4. **Geri izleme işaretçileri `bytearray`:** Konum başına 1 bayt; 40 milyon baz için durum başına yaklaşık 40 MB.
5. **Bloklar halinde işleme:** Yayılımlar 1 milyonluk bloklar halinde Python listesine çevrilir; bellek kullanımı sınırlı kalır.

**Karşılaştırma:** Aynı 200.000 bazlık parçada, durumlar üzerinde iç döngü ve her adımda tablo araması yapan düz uygulama 0,84 sn, bu uygulama 0,03 sn sürdü (yaklaşık 25 kat hızlı).

Viterbi'nin kendisi konumlar boyunca sıralı olduğu için tamamen vektörleştirilemez; daha fazla hız için Numba veya C uzantısı kullanılabilir. Bu boyuttaki bir kromozom için mevcut süre yeterlidir.
