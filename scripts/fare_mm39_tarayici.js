/*
 * Bonus 2 – Aynı analizin fare (mm39) ortolog bölgesinde tekrarlanması
 *
 * Neden JavaScript: Analiz, UCSC REST API'sinden (api.genome.ucsc.edu) veriyi indirip
 * tarayıcının içinde çalıştırıldı; çalışma ortamımızın internet erişimi yoktu.
 * Çalıştırma: tarayıcıda https://api.genome.ucsc.edu/ adresini açın, geliştirici
 * konsoluna bu dosyanın tamamını yapıştırın, sonra:
 *     const insan = await CPG.analiz(CPG.INSAN);     // doğrulama: hg38 chr21
 *     const bolge = await CPG.ortologBolge();        // fare mm39 chr16 + chr17 + chr10 ortolog blokları
 *     const fare  = await CPG.analiz(bolge);
 *     console.log(JSON.stringify({insan, fare}, null, 1));
 * Sonuçlar results/bonus/fare_mm39/sonuclar.json dosyasında (2026-12-22 çalıştırması).
 *
 * Yöntemler depodaki Python betikleriyle birebir aynıdır:
 *   kural tabanlı tarama : scripts/kural_tabanli_tarama_tum_uyeB.py (200/50, GC>%50, o/e>0,6,
 *                          örtüşen ya da bitişik pencereler birleşir, ≥200 bp; maskeli taramada
 *                          küçük harf = tekrar = N)
 *   HMM + Viterbi        : scripts/viterbi_uyeD.py, parametreler results/uyeC/hmm_parametreleri.json
 *                          (İNSAN chr21'den kestirilen parametreler farede değiştirilmeden kullanılır)
 *   değerlendirme        : scripts/degerlendirme_uyeE.py (baz düzeyi, ada düzeyi, TSS zenginleşmesi)
 * Doğrulama: aynı kod hg38 chr21'de çalıştırılıp depodaki sonuçlarla (4.336 / 1.723 / 3.953 /
 * 4.158 ada) karşılaştırılır.
 */
const CPG = (() => {
  const API = "https://api.genome.ucsc.edu";
  const INSAN = { genome: "hg38", bloklar: [{ chrom: "chr21", start: 0, end: 46709983 }] };

  // Üye C'nin parametreleri (results/uyeC/hmm_parametreleri.json), A,C,G,T sırasıyla
  const P = {
    pi: [0.9913071342613656, 0.008692865738634412],
    A: [[0.9999887519116089, 1.124808839115245e-05], [0.0012826914137153286, 0.9987173085862847]],
    es: [[0.29617412762446554, 0.2028982082825629, 0.20398348380210748, 0.2969441802908641],
         [0.1453852069511719, 0.3502071807350612, 0.3444910585156447, 0.15991655379812217]],
    ed: [[[0.331888262016338, 0.1719121127024785, 0.23398260578771665, 0.2622170194934669], [0.3600020190990899, 0.24784180879528495, 0.05288266082533528, 0.3392735112802899], [0.29629514041326677, 0.20528707385282527, 0.24912587488066937, 0.24929191085323862], [0.21685722733277465, 0.20145444327114487, 0.2462926026451865, 0.33539572675089396]], [[0.1739490169812064, 0.2966195185374887, 0.41032662227650607, 0.11910484220479886], [0.15598664724844954, 0.3686815794210535, 0.2937932614422935, 0.18153851188820344], [0.15529325280471812, 0.3471084045476948, 0.3599979951382102, 0.1376003475093769], [0.07495475477986632, 0.36511548730446003, 0.3623559768487824, 0.19757378106689125]]], // ed[durum][önceki][baz]
  };

  async function json(url) {
    for (let i = 0; i < 4; i++) {
      const r = await fetch(url);
      if (r.ok) return r.json();
      await new Promise(res => setTimeout(res, 2000 * (i + 1)));
    }
    throw new Error("indirilemedi: " + url);
  }

  // Bir ya da birkaç bloğu (ortolog bölge birden çok kromozomda olabilir) tek diziye ekler.
  // Bloklar arasına N konur; her bloğun dizideki başlangıcı, kendi kromozom koordinatıyla
  // 50'ye göre aynı kalanı verecek biçimde seçilir, böylece pencere ızgarası her blokta
  // kromozomun 0. bazından başlayan ızgarayla aynı olur.
  function yerlesim(b) {
    let poz = 0; const y = [];
    for (const k of b.bloklar) {
      poz += ((k.start - poz) % 50 + 50) % 50;
      y.push({ ...k, ofset: poz }); poz += k.end - k.start + 1000;
    }
    return { y, n: poz - 1000 };
  }

  async function dizi(b) {
    const { y, n } = yerlesim(b), parca = 5_000_000;
    const kod = new Int8Array(n).fill(4), tekrar = new Uint8Array(n);
    for (const k of y) {
      for (let s = k.start; s < k.end; s += parca) {
        const e = Math.min(k.end, s + parca);
        const j = await json(`${API}/getData/sequence?genome=${b.genome};chrom=${k.chrom};start=${s};end=${e}`);
        const d = j.dna;
        if (d.length !== e - s) throw new Error("eksik dizi " + s);
        for (let i = 0; i < d.length; i++) {
          const c = d.charCodeAt(i), x = k.ofset + s - k.start + i;
          let v = 4;
          if (c === 65 || c === 97) v = 0; else if (c === 67 || c === 99) v = 1;
          else if (c === 71 || c === 103) v = 2; else if (c === 84 || c === 116) v = 3;
          kod[x] = v; tekrar[x] = c >= 97 ? 1 : 0;
        }
      }
    }
    return { kod, tekrar };
  }

  // kural tabanlı tarama (pencere ızgarası yerlesim() ile kromozom koordinatına hizalı)
  function tara(kod, tekrar, b, maskeli, win = 200, step = 50, gcTh = 50, oeTh = 0.6, minLen = 200) {
    const n = kod.length;
    const kC = new Int32Array(n + 1), kG = new Int32Array(n + 1), kN = new Int32Array(n + 1), kCG = new Int32Array(n + 1);
    for (let i = 0; i < n; i++) {
      const v = (maskeli && tekrar[i]) ? 4 : kod[i];
      kC[i + 1] = kC[i] + (v === 1); kG[i + 1] = kG[i] + (v === 2); kN[i + 1] = kN[i] + (v === 4);
      const v2 = i + 1 < n ? ((maskeli && tekrar[i + 1]) ? 4 : kod[i + 1]) : 4;
      kCG[i + 1] = kCG[i] + (v === 1 && v2 === 2);
    }
    const ilk = 0; // yerlesim() ızgarayı hizaladı
    const adalar = []; let cs = -1, ce = -1, aday = 0;
    for (let a = ilk; a + win <= n; a += step) {
      const e = a + win;
      if (kN[e] - kN[a]) continue;
      const c = kC[e] - kC[a], g = kG[e] - kG[a], cg = kCG[e - 1] - kCG[a];
      const gc = 100 * (c + g) / win, oe = c && g ? cg * win / (c * g) : 0;
      if (!(gc > gcTh && oe > oeTh)) continue;
      aday++;
      if (cs >= 0 && a <= ce) ce = Math.max(ce, e); else { if (cs >= 0) adalar.push([cs, ce]); cs = a; ce = e; }
    }
    if (cs >= 0) adalar.push([cs, ce]);
    return { adalar: adalar.filter(([s, e]) => e - s >= minLen), aday };
  }

  // log-uzay Viterbi, iki durum; N'lerde bölünür, her parça başlangıç olasılığıyla başlar
  function viterbi(kod, dinuk) {
    const n = kod.length, adalar = [];
    const lA = P.A.map(r => r.map(Math.log)), les = P.es.map(r => r.map(Math.log));
    const led = P.ed.map(s => s.map(r => r.map(Math.log)));
    const bp = new Uint8Array(2 * n);
    let i = 0;
    while (i < n) {
      while (i < n && kod[i] === 4) i++;
      if (i >= n) break;
      let j = i; while (j < n && kod[j] !== 4) j++;
      let v0 = Math.log(P.pi[0]) + les[0][kod[i]], v1 = Math.log(P.pi[1]) + les[1][kod[i]];
      for (let t = i + 1; t < j; t++) {
        const p = kod[t - 1], x = kod[t];
        const e0 = dinuk ? led[0][p][x] : les[0][x], e1 = dinuk ? led[1][p][x] : les[1][x];
        let a = v0 + lA[0][0], c = v1 + lA[1][0], n0, n1;
        if (a >= c) { n0 = a; bp[2 * t] = 0; } else { n0 = c; bp[2 * t] = 1; }
        a = v0 + lA[0][1]; c = v1 + lA[1][1];
        if (a >= c) { n1 = a; bp[2 * t + 1] = 0; } else { n1 = c; bp[2 * t + 1] = 1; }
        v0 = n0 + e0; v1 = n1 + e1;
      }
      let s = v0 >= v1 ? 0 : 1, son = -1;
      for (let t = j - 1; t >= i; t--) {
        if (s === 1 && son < 0) son = t + 1;
        if (s === 0 && son >= 0) { adalar.push([t + 1, son]); son = -1; }
        if (t > i) s = bp[2 * t + s];
      }
      if (son >= 0) adalar.push([i, son]);
      i = j;
    }
    return adalar.sort((a, b) => a[0] - b[0]);
  }

  function ozellik(kod, adalar) {
    let klasik = 0; const L = [], gcs = [], oes = [];
    for (const [s, e] of adalar) {
      let c = 0, g = 0, cg = 0;
      for (let t = s; t < e; t++) { c += kod[t] === 1; g += kod[t] === 2; if (t + 1 < e && kod[t] === 1 && kod[t + 1] === 2) cg++; }
      const n = e - s, gc = (c + g) / n, oe = c && g ? cg * n / (c * g) : 0;
      L.push(n); gcs.push(gc); oes.push(oe);
      if (n >= 200 && gc > 0.5 && oe > 0.6) klasik++;
    }
    const med = a => { const b = [...a].sort((x, y) => x - y); return b.length ? (b.length % 2 ? b[(b.length - 1) / 2] : (b[b.length / 2 - 1] + b[b.length / 2]) / 2) : null; };
    return { medyan_uzunluk: med(L), medyan_gc: med(gcs), medyan_oe: med(oes), klasik_olcutu_saglayan: klasik };
  }

  function karsilastir(adalar, ucsc, n) {
    const mk = new Uint8Array(n), mu = new Uint8Array(n);
    for (const [s, e] of adalar) mk.fill(1, s, e);
    for (const [s, e] of ucsc) mu.fill(1, s, e);
    let kes = 0, kb = 0, ub = 0;
    for (let i = 0; i < n; i++) { kb += mk[i]; ub += mu[i]; kes += mk[i] & mu[i]; }
    const herhangi = (m, s, e) => { for (let t = s; t < e; t++) if (m[t]) return 1; return 0; };
    const yak = ucsc.reduce((a, [s, e]) => a + herhangi(mk, s, e), 0);
    const ort = adalar.reduce((a, [s, e]) => a + herhangi(mu, s, e), 0);
    const duy = kes / ub, kesin = kb ? kes / kb : 0;
    return { ada_sayisi: adalar.length, toplam_bp: kb, baz_duyarlilik: +duy.toFixed(4), baz_kesinlik: +kesin.toFixed(4),
             baz_F1: +(2 * duy * kesin / (duy + kesin)).toFixed(4), jaccard: +(kes / (kb + ub - kes)).toFixed(4),
             ucsc_yakalanan_ada: yak, ada_duyarlilik: +(yak / ucsc.length).toFixed(4),
             ada_kesinlik: adalar.length ? +(ort / adalar.length).toFixed(4) : 0 };
  }

  // TSS zenginleşmesi: ada içine düşen TSS oranı / aynı uzunluktaki adalar N dışına rastgele konunca
  function tssKat(adalar, tss, kod, tekrarSayi = 200, tohum = 21) {
    let r = tohum >>> 0; const rnd = () => ((r = (r * 1664525 + 1013904223) >>> 0) / 4294967296);
    const icinde = a => {
      const iv = [...a].sort((x, y) => x[0] - y[0]); let say = 0;
      const bas = iv.map(x => x[0]), son = []; let mx = -1; for (const x of iv) { mx = Math.max(mx, x[1]); son.push(mx); }
      for (const t of tss) { let lo = 0, hi = bas.length - 1, k = -1; while (lo <= hi) { const m = (lo + hi) >> 1; if (bas[m] <= t) { k = m; lo = m + 1; } else hi = m - 1; }
        if (k >= 0 && t < son[k]) say++; }
      return say / tss.length;
    };
    const izin = []; let i = 0; const n = kod.length;
    while (i < n) { while (i < n && kod[i] === 4) i++; let j = i; while (j < n && kod[j] !== 4) j++; if (j > i) izin.push([i, j]); i = j; }
    const kum = [0]; for (const [s, e] of izin) kum.push(kum[kum.length - 1] + e - s);
    const g = icinde(adalar); let top = 0;
    for (let k = 0; k < tekrarSayi; k++) {
      const yeni = adalar.map(([s, e]) => { const L = e - s;
        for (;;) { const u = Math.floor(rnd() * kum[kum.length - 1]); let lo = 0, hi = izin.length - 1;
          while (lo < hi) { const m = (lo + hi + 1) >> 1; if (kum[m] <= u) lo = m; else hi = m - 1; }
          const b = izin[lo][0] + (u - kum[lo]); if (b + L <= izin[lo][1]) return [b, b + L]; } });
      top += icinde(yeni);
    }
    const rast = top / tekrarSayi;
    return { tss_sayisi: tss.length, tss_ada_icinde: +g.toFixed(4), tss_rastgele: +rast.toFixed(4), tss_kat: +(g / rast).toFixed(2) };
  }

  async function ucscAdalari(b) {
    const out = [];
    for (const k of yerlesim(b).y) {
      const j = await json(`${API}/getData/track?genome=${b.genome};track=cpgIslandExt;chrom=${k.chrom};start=${k.start};end=${k.end}`);
      for (const x of (j.cpgIslandExt || j[k.chrom] || []))
        if (x.chromStart >= k.start && x.chromEnd <= k.end) out.push([x.chromStart - k.start + k.ofset, x.chromEnd - k.start + k.ofset]);
    }
    return out.sort((a, c) => a[0] - c[0]);
  }

  async function tssler(b) {
    const tss = [];
    for (const k of yerlesim(b).y) {
      const j = await json(`${API}/getData/track?genome=${b.genome};track=ncbiRefSeqCurated;chrom=${k.chrom};start=${k.start};end=${k.end}`);
      const set = new Set();
      for (const x of (j.ncbiRefSeqCurated || j[k.chrom] || [])) {
        const t = x.strand === "+" ? x.txStart : x.txEnd - 1;
        if (t >= k.start && t < k.end) set.add(t + x.strand);
      }
      for (const v of set) tss.push(parseInt(v) - k.start + k.ofset);
    }
    return { tss };
  }

  // İnsan chr21'deki RefSeq (NM_) genlerinin fare ortologları: aynı gen adı (büyük-küçük harf
  // farkı yok sayılır). Bilinen üç ortolog bölgenin (mm39 chr16, chr17, chr10) her birinde
  // ortolog genlerin kapladığı aralık, iki yanına 100 kb eklenerek alınır.
  async function ortologBolge(genom = "mm39", kromlar = ["chr16", "chr17", "chr10"], pay = 100000) {
    const ins = await json(`${API}/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr21`);
    const insGen = new Set((ins.ncbiRefSeqCurated || ins.chr21).filter(x => x.name.startsWith("NM_")).map(x => x.name2.toUpperCase()));
    const bloklar = [], genler = {};
    for (const kr of kromlar) {
      const f = await json(`${API}/getData/track?genome=${genom};track=ncbiRefSeqCurated;chrom=${kr}`);
      const kay = (f.ncbiRefSeqCurated || f[kr]).filter(x => x.name.startsWith("NM_") && insGen.has(x.name2.toUpperCase()));
      if (!kay.length) continue;
      const s = Math.min(...kay.map(x => x.txStart)), e = Math.max(...kay.map(x => x.txEnd));
      bloklar.push({ chrom: kr, start: Math.max(0, s - pay), end: e + pay });
      genler[kr] = new Set(kay.map(x => x.name2.toUpperCase())).size;
    }
    return { genome: genom, bloklar, ortolog_gen: genler, insan_gen: insGen.size };
  }

  async function analiz(b, tssTekrar = 1000) {
    const t0 = Date.now();
    const { kod, tekrar } = await dizi(b);
    let nN = 0, c = 0, g = 0, cg = 0, tk = 0;
    for (let i = 0; i < kod.length; i++) { const v = kod[i]; if (v === 4) { nN++; continue; }
      c += v === 1; g += v === 2; tk += tekrar[i]; if (i + 1 < kod.length && v === 1 && kod[i + 1] === 2) cg++; }
    const acgt = kod.length - nN;
    const ucsc = await ucscAdalari(b), T = await tssler(b);
    const sonuc = { bolge: b, uzunluk: kod.length, acgt, gc: +(100 * (c + g) / acgt).toFixed(2),
      cpg_oe: +(cg * acgt / (c * g)).toFixed(3), tekrar_orani: +(tk / acgt).toFixed(3), ucsc_ada: ucsc.length,
      ucsc_ada_mb: +(ucsc.length / (acgt / 1e6)).toFixed(1), tss: T.tss.length, yontemler: {} };
    const ekle = (ad, adalar, aday) => {
      sonuc.yontemler[ad] = { ...karsilastir(adalar, ucsc, kod.length), ...ozellik(kod, adalar),
                              ...tssKat(adalar, T.tss, kod, tssTekrar), ...(aday !== undefined ? { aday_pencere: aday } : {}) };
    };
    for (const m of [false, true]) { const r = tara(kod, tekrar, b, m); ekle(m ? "kural_maskeli" : "kural_maskesiz", r.adalar, r.aday); }
    ekle("hmm_basit", viterbi(kod, false));
    ekle("hmm_dinukleotit", viterbi(kod, true));
    sonuc.ucsc_tss = tssKat(ucsc, T.tss, kod, tssTekrar);
    sonuc.ucsc_ozellik = ozellik(kod, ucsc);
    sonuc.sure_sn = (Date.now() - t0) / 1000;
    return sonuc;
  }

  return { INSAN, P, analiz, ortologBolge, dizi, tara, viterbi, ucscAdalari };
})();
