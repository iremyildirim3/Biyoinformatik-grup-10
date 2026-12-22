/*
 * İki durumlu HMM için hızlı çekirdek (Baum–Welch E adımı ve Viterbi).
 * scripts/baum_welch_bonus.py tarafından ctypes ile çağrılır; betik bu dosyayı
 * gerekirse kendisi derler:  gcc -O3 -shared -fPIC -o hmm_cekirdek.so hmm_cekirdek.c -lm
 *
 * Diziler 0..3 (A,C,G,T) kodlu, N içermeyen tek bir parçadır.
 * model 0: basit yayılım  e[s][b]          (4 değer)
 * model 1: dinükleotit    e[s][önceki][b]  (16 değer); ilk baz için basit yayılım kullanılır.
 * Ölçekli ileri–geri (Rabiner, 1989): her adımda alfa toplamı 1'e bölünür,
 * log-olabilirlik ölçek katsayılarının logaritmalarının toplamıdır.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

static inline double yay(int model, const double *es, const double *ed,
                         int s, int onceki, int b) {
    if (model == 0 || onceki < 0) return es[s * 4 + b];
    return ed[s * 16 + onceki * 4 + b];
}

/* Bir parçanın beklenen sayımlarını *ekler*. Döner: parçanın log-olabilirliği. */
double estep(const signed char *x, long n, int model,
             const double *pi, const double *A, const double *es, const double *ed,
             double *c_pi, double *c_A, double *c_es, double *c_ed) {
    double *al = (double *)malloc(sizeof(double) * 2 * n);
    double *sc = (double *)malloc(sizeof(double) * n);
    if (!al || !sc) { free(al); free(sc); return NAN; }
    double ll = 0.0;
    /* ileri */
    for (int s = 0; s < 2; s++) al[s] = pi[s] * yay(model, es, ed, s, -1, x[0]);
    double z = al[0] + al[1]; sc[0] = z; al[0] /= z; al[1] /= z; ll += log(z);
    for (long t = 1; t < n; t++) {
        int p = x[t - 1], b = x[t];
        double a0 = al[2 * (t - 1)], a1 = al[2 * (t - 1) + 1];
        double n0 = (a0 * A[0] + a1 * A[2]) * yay(model, es, ed, 0, p, b);
        double n1 = (a0 * A[1] + a1 * A[3]) * yay(model, es, ed, 1, p, b);
        z = n0 + n1; sc[t] = z;
        al[2 * t] = n0 / z; al[2 * t + 1] = n1 / z; ll += log(z);
    }
    /* geri: beta ölçekli, aynı katsayılarla */
    double b0 = 1.0, b1 = 1.0;
    for (long t = n - 1; t >= 0; t--) {
        int b = x[t];
        int p = t > 0 ? x[t - 1] : -1;
        double g0 = al[2 * t] * b0, g1 = al[2 * t + 1] * b1;
        double g = g0 + g1; g0 /= g; g1 /= g;          /* durum olasılıkları (gamma) */
        if (model == 0 || p < 0) { c_es[0 * 4 + b] += g0; c_es[1 * 4 + b] += g1; }
        else { c_ed[0 * 16 + p * 4 + b] += g0; c_ed[1 * 16 + p * 4 + b] += g1; }
        if (t == 0) { c_pi[0] += g0; c_pi[1] += g1; break; }
        /* xi(t-1,t) ve bir önceki beta */
        double e0 = yay(model, es, ed, 0, p, b), e1 = yay(model, es, ed, 1, p, b);
        double a0 = al[2 * (t - 1)], a1 = al[2 * (t - 1) + 1];
        double w0 = e0 * b0 / sc[t], w1 = e1 * b1 / sc[t];
        c_A[0] += a0 * A[0] * w0; c_A[1] += a0 * A[1] * w1;
        c_A[2] += a1 * A[2] * w0; c_A[3] += a1 * A[3] * w1;
        double nb0 = A[0] * w0 + A[1] * w1;
        double nb1 = A[2] * w0 + A[3] * w1;
        b0 = nb0; b1 = nb1;
    }
    free(al); free(sc);
    return ll;
}

/* Log-uzay Viterbi; yol[] 0/1 doldurulur. Döner: en iyi yolun log-olasılığı. */
double viterbi(const signed char *x, long n, int model,
               const double *pi, const double *A, const double *es, const double *ed,
               unsigned char *yol) {
    unsigned char *bp = (unsigned char *)malloc(2 * n);
    if (!bp) return NAN;
    double lA[4]; for (int i = 0; i < 4; i++) lA[i] = log(A[i]);
    double v0 = log(pi[0]) + log(yay(model, es, ed, 0, -1, x[0]));
    double v1 = log(pi[1]) + log(yay(model, es, ed, 1, -1, x[0]));
    double les[8], led[32];
    for (int i = 0; i < 8; i++) les[i] = log(es[i]);
    for (int i = 0; i < 32; i++) led[i] = ed ? log(ed[i]) : 0.0;
    bp[0] = bp[1] = 0;
    for (long t = 1; t < n; t++) {
        int p = x[t - 1], b = x[t];
        double e0 = model == 0 ? les[b] : led[p * 4 + b];
        double e1 = model == 0 ? les[4 + b] : led[16 + p * 4 + b];
        double a = v0 + lA[0], c = v1 + lA[2], n0, n1;
        if (a >= c) { n0 = a; bp[2 * t] = 0; } else { n0 = c; bp[2 * t] = 1; }
        a = v0 + lA[1]; c = v1 + lA[3];
        if (a >= c) { n1 = a; bp[2 * t + 1] = 0; } else { n1 = c; bp[2 * t + 1] = 1; }
        v0 = n0 + e0; v1 = n1 + e1;
    }
    int s = v0 >= v1 ? 0 : 1;
    double best = s ? v1 : v0;
    for (long t = n - 1; t > 0; t--) { yol[t] = s; s = bp[2 * t + s]; }
    yol[0] = s;
    free(bp);
    return best;
}
