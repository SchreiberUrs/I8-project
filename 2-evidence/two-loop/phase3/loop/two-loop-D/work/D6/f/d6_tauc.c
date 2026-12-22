/* Track D, INSTR-D-0006: compiled tau-space kernels (Clifford basis E_A, |A| <= 5, 1024 elements), mod p (p < 2^21).
   All vectors are int64 arrays of length 1024, values in [0, p).  Phase codes: 0 = +1, 1 = -1, 2 = +i, 3 = -i
   (i = sqrt(-1) mod p).  Tables: idx[mu][A], code[mu][A] for  Gamma^mu E_A = ph E_idx (right action) or E_A Gamma^mu (left action).
   Build: gcc -O3 -march=native -shared -fPIC -o d6_tauc.so d6_tauc.c */
#include <stdint.h>
typedef int64_t i64;
/* one gamma: dst[v][A] = ph(code[A]) * src[v][idx[A]] */
void gam1(const i64 *src, i64 *dst, i64 nvec, const i64 *idx, const i64 *code, i64 p, i64 ip) {
    for (i64 v = 0; v < nvec; v++) {
        const i64 *s = src + v*1024; i64 *d = dst + v*1024;
        for (int A = 0; A < 1024; A++) {
            i64 x = s[idx[A]]; int c = (int)code[A];
            if (c >= 2) x = (x*ip) % p;
            if (c & 1) x = x ? p - x : 0;
            d[A] = x;
        }
    }
}
/* slash: dst[v][A] = sum_a w[v % B][a] * ph(code[a][A]) * src[v][idx[a][A]]   (w: B x 11, idx/code: 11 x 1024)
   (v2: products < 2^42 accumulated unreduced in four phase buckets, one reduction per element) */
void slash(const i64 *src, i64 *dst, i64 nvec, i64 B, const i64 *w, const i64 *idx, const i64 *code, i64 p, i64 ip) {
    for (i64 v = 0; v < nvec; v++) {
        const i64 *s = src + v*1024; i64 *d = dst + v*1024; const i64 *wv = w + (v % B)*11;
        for (int A = 0; A < 1024; A++) {
            i64 acc[4] = {0, 0, 0, 0};
            for (int a = 0; a < 11; a++) {
                i64 wa = wv[a]; if (!wa) continue;
                acc[code[a*1024 + A]] += wa*s[idx[a*1024 + A]];
            }
            i64 re = (acc[0] - acc[1]) % p; if (re < 0) re += p;
            i64 im = (acc[2] - acc[3]) % p; if (im < 0) im += p;
            d[A] = (re + (im*ip) % p) % p;
        }
    }
}
/* weighted dot: out[v] = sum_A om[A] * Z[v][A] * W[v][A]  mod p   (v2: 128-bit accumulator) */
void wdot(const i64 *Z, const i64 *W, i64 nvec, const i64 *om, i64 p, i64 *out) {
    for (i64 v = 0; v < nvec; v++) {
        const i64 *z = Z + v*1024, *w = W + v*1024; unsigned __int128 acc = 0;
        for (int A = 0; A < 1024; A++) acc += (unsigned __int128)((om[A]*z[A]) % p)*(unsigned __int128)w[A];
        out[v] = (i64)(acc % (unsigned __int128)p);
    }
}
