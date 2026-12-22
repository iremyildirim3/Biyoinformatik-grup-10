
## 2026-12-21 – Tüm kromozom taraması (Üye B)
- **Amaç:** Bölge 2 için yapılan kural tabanlı taramayı chr21'in tamamına genişletmek.
- **İstem:** Çalışma Google Colab'da yapıldı. Önce kromozomun bir kısmı (bölge 2) tarandı; ardından Claude'dan aynı tarama kodunu beş bölgenin her birine uygulaması ve sonuçları tek bir tüm kromozom listesinde birleştirmesi istendi.
- **Sonuç:** `scan_one_region.py`; N içermeyen 801.555 pencerenin 17.659'u eşiği geçti ve birleştirilince 4.312 ada çıktı (bölge 1–5: 733 / 420 / 477 / 808 / 1.874). UCSC adalarının 442'si bu adalarla örtüştü.
- **Doğrulama:** (1) Bölge 2'nin sonucu (160.351 pencere, 1.358 aday, 420 ada) önceki bölge 2 taramasıyla aynı çıktı. (2) Bölge 3, 4 ve 5'te eşiği geçen pencere sayıları (1.553 / 3.278 / 7.208), üyelerin kendi bölge QC'lerinde bulduğu sayılarla aynı. (3) Bölge sınırlarında birleşen ada olmadığı kontrol edildi.
