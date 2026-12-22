/* Stage S2: the numerator of a labelled theta term as a sparse polynomial in the 15 loop offsets, in C.
   Strategy agent B, I8 project.  Same algorithm as numerator_poly in s2_hv_degrees.py (which is the reference).
   A monomial is a 64-bit key: 4 bits for the exponent of each of the 15 variables y_{a,l}, variable index 5 a + l.
   Coefficients are residues of a prime below 2^26.  Build: gcc -O2 -shared -fPIC [-DPRIME=...] -o s2_numer.so s2_numer.c   (the prime is fixed at compile time) */
#include <stdint.h>
#include <string.h>
typedef int64_t i64; typedef uint64_t u64;
#ifndef PRIME
#define PRIME 67108859LL
#endif
#define P PRIME          /* a compile-time constant, so that the compiler reduces without division */
static inline i64 md(i64 x) { x %= P; return x < 0 ? x + P : x; }
#define UNIT(a, l) (1ULL << (4 * (5 * (a) + (l))))

/* ---- accumulator: open-addressing hash table ---- */
#ifndef HB
#define HB 17          /* production size; the self-test builds a second kernel with larger tables for generic momenta */
#endif
#define HS (1 << HB)
static u64 hk[HS]; static i64 hv[HS]; static int hused[HS]; static int hn = 0; static unsigned char hocc[HS];
static int overflow = 0;
static inline void acc_clear(void) { for (int i = 0; i < hn; i++) hocc[hused[i]] = 0; hn = 0; }
static inline void acc_add(u64 k, i64 v) {
    unsigned s = (unsigned)((k * 0x9E3779B97F4A7C15ULL) >> (64 - HB));
    while (hocc[s] && hk[s] != k) s = (s + 1) & (HS - 1);
    if (!hocc[s]) { if (hn >= HS / 2) { overflow = 1; return; } hocc[s] = 1; hk[s] = k; hv[s] = v; hused[hn++] = s; }
    else { i64 t = hv[s] + v; if (t >= P) t -= P; hv[s] = t; }
}
/* ---- union of the supports of all numerators since union_reset(): key -> running index ---- */
#ifndef GB
#define GB 20
#endif
#define GS (1 << GB)
static u64 gk[GS]; static int gi[GS]; static unsigned char gocc[GS]; static u64 gkeys[GS / 2]; static int gn = 0;
void union_reset(void) { memset(gocc, 0, sizeof gocc); gn = 0; }
i64 union_size(void) { return gn; }
void union_keys(u64 *out) { memcpy(out, gkeys, (size_t)gn * sizeof(u64)); }
static inline int union_index(u64 k) {
    unsigned s = (unsigned)((k * 0x9E3779B97F4A7C15ULL) >> (64 - GB));
    while (gocc[s] && gk[s] != k) s = (s + 1) & (GS - 1);
    if (!gocc[s]) { if (gn >= GS / 2) { overflow = 1; return 0; } gocc[s] = 1; gk[s] = k; gi[s] = gn; gkeys[gn] = k; gn++; }
    return gi[s];
}
i64 prime_of_build(void) { return P; }
/* ---- polynomials in an arena ---- */
#ifndef ARENA_BITS
#define ARENA_BITS 21
#endif
#define ARENA (1 << ARENA_BITS)
static u64 ak[ARENA]; static i64 ac[ARENA]; static int ap = 0;
typedef struct { int s, n; } Poly;
static Poly acc_out(void) {
    Poly p; p.s = ap; p.n = 0;
    for (int i = 0; i < hn; i++) { int s = hused[i]; if (hv[s]) { if (ap >= ARENA) { overflow = 1; break; } ak[ap] = hk[s]; ac[ap] = hv[s]; ap++; p.n++; } }
    acc_clear(); return p;
}
static inline void acc_mul(Poly A, Poly B) {
    for (int i = 0; i < A.n; i++) { u64 ka = ak[A.s + i]; i64 ca = ac[A.s + i];
        for (int j = 0; j < B.n; j++) acc_add(ka + ak[B.s + j], ca * ac[B.s + j] % P); }
}
/* ---- epsilon tensor ---- */
static int EI[120][5], ES[120], HJn[125], HJe[125][2], eps_ready = 0;
static void eps_init(void) {
    int n = 0; memset(HJn, 0, sizeof HJn);
    for (int c = 0; c < 3125; c++) {
        int x[5], t = c, ok = 1, s = 1;
        for (int i = 0; i < 5; i++) { x[i] = t % 5; t /= 5; }
        for (int i = 0; i < 5 && ok; i++) for (int j = i + 1; j < 5; j++) { if (x[i] == x[j]) { ok = 0; break; } if (x[i] > x[j]) s = -s; }
        if (!ok) continue;
        for (int i = 0; i < 5; i++) EI[n][i] = x[i];
        ES[n] = s; int tg = x[0] * 25 + x[2] * 5 + x[4]; HJe[tg][HJn[tg]++] = n; n++;
    }
    eps_ready = 1;
}
typedef struct { i64 c0; i64 c[5]; } Lin;     /* c0 + sum_l c[l] y_{a,l} */

/* kinds: 0 = B, 1 = J, 2 = Sp, 3 = Sm */
static void chain(int a, int ma, const int *kinds, const int *legs, const i64 *mom, const i64 *pol, i64 accm[][5], Poly C[5][5]) {
    for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) { acc_clear(); if (i == j) acc_add(0, 1); C[i][j] = acc_out(); }
    for (int pos = 0; pos < ma; pos++) {
        Lin M[5][5]; memset(M, 0, sizeof M);
        const i64 *h = mom + 5 * legs[pos], *pl = pol + 5 * legs[pos]; int kind = kinds[pos];
        if (kind == 0) {
            for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) M[i][j].c0 = md(h[i] * pl[j] % P - pl[i] * h[j] % P);
        } else if (kind == 1) {
            const i64 *A = accm[pos + 1];
            for (int e = 0; e < 120; e++) {
                int i = EI[e][0], j = EI[e][1], k = EI[e][2], l = EI[e][3], m = EI[e][4];
                i64 t = h[j] * pl[k] % P; if (!t) continue;
                t = md(-ES[e] * t);                                   /* coefficient of (y_l + A_l) */
                M[i][m].c[l] = (M[i][m].c[l] + t) % P; M[i][m].c0 = (M[i][m].c0 + t * A[l]) % P;
            }
        } else {
            int sg = (kind == 2) ? -1 : 1; const i64 *A = accm[kind == 2 ? pos + 1 : pos];     /* p_l = sg (y_l + A_l) */
            Lin vp; memset(&vp, 0, sizeof vp);
            for (int l = 0; l < 5; l++) { vp.c[l] = md(sg * pl[l]); vp.c0 = (vp.c0 + md(sg * (A[l] * pl[l] % P))) % P; }
            Lin R[5][5]; memset(R, 0, sizeof R);
            for (int i = 0; i < 5; i++) for (int n = 0; n < 5; n++) {
                R[i][n].c[i] = md(sg * pl[n]); R[i][n].c0 = md(sg * (A[i] * pl[n] % P));
                if (i == n) { R[i][n].c0 = md(R[i][n].c0 - vp.c0); for (int l = 0; l < 5; l++) R[i][n].c[l] = md(R[i][n].c[l] - vp.c[l]); }
            }
            for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) M[i][j] = (kind == 2) ? R[i][j] : R[j][i];
        }
        Poly N[5][5];
        for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) {
            acc_clear();
            for (int k = 0; k < 5; k++) {
                Poly X = C[i][k]; const Lin *L = &M[k][j]; if (!X.n) continue;
                for (int t = 0; t < X.n; t++) {
                    u64 key = ak[X.s + t]; i64 c = ac[X.s + t];
                    if (L->c0) acc_add(key, c * L->c0 % P);
                    for (int l = 0; l < 5; l++) if (L->c[l]) acc_add(key + UNIT(a, l), c * L->c[l] % P);
                }
            }
            N[i][j] = acc_out();
        }
        memcpy(C, N, sizeof N);
    }
}
/* hub: kind 1 = J, 0 = BF with its gamma leg on path g;  leg momenta p[a][j] = sg y_{a,j} + q[a][j] */
static void hub(int kind, int g, int sg, i64 q[3][5], Poly T[125]) {
    if (kind == 1) {
        for (int t = 0; t < 125; t++) {
            acc_clear();
            for (int u = 0; u < HJn[t]; u++) {
                int e = HJe[t][u], j = EI[e][1], l = EI[e][3]; i64 s = md(ES[e]);
                acc_add(UNIT(1, j) + UNIT(2, l), s);
                i64 x = md(sg * q[2][l]) * s % P; if (x) acc_add(UNIT(1, j), x);
                i64 y = md(sg * q[1][j]) * s % P; if (y) acc_add(UNIT(2, l), y);
                i64 z = q[1][j] * q[2][l] % P * s % P; if (z) acc_add(0, z);
            }
            T[t] = acc_out();
        }
    } else {
        int a1 = (g == 0) ? 1 : 0, a2 = (g == 2) ? 1 : 2, idx[3];
        for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) for (int n = 0; n < 5; n++) {
            acc_clear();
            if (j == n) { acc_add(UNIT(g, i), md(sg)); if (q[g][i]) acc_add(0, q[g][i]); }
            if (i == n) { acc_add(UNIT(g, j), md(-sg)); if (q[g][j]) acc_add(0, md(-q[g][j])); }
            idx[a1] = i; idx[a2] = j; idx[g] = n; T[idx[0] * 25 + idx[1] * 5 + idx[2]] = acc_out();
        }
    }
}
/* numerators of one labelled pattern for ncfg sets of polarizations.
   m[3]; hubs = (kind1, g1, kind2, g2); kinds[10], legs[10] in path order; mom[10*5]; pols[ncfg*10*5]; all residues in [0, P).
   Output: counts[cfg] terms per configuration; for each term its index in the union of supports, and its coefficient.  Returns the number of terms, or -1 / -2. */
i64 numerators(const int *m, const int *hubs, const int *kinds, const int *legs, const i64 *mom, const i64 *pols, i64 ncfg,
               int *oidx, i64 *ocoefs, i64 *counts, i64 cap) {
    if (!eps_ready) eps_init(); overflow = 0; acc_clear();
    int off[3] = {0, m[0], m[0] + m[1]}; i64 accm[3][8][5], Q[3][5], q0[3][5]; memset(q0, 0, sizeof q0);
    for (int a = 0; a < 3; a++) {
        for (int l = 0; l < 5; l++) accm[a][0][l] = 0;
        for (int e = 1; e <= m[a]; e++) for (int l = 0; l < 5; l++) accm[a][e][l] = (accm[a][e - 1][l] + mom[5 * legs[off[a] + e - 1] + l]) % P;
        for (int l = 0; l < 5; l++) Q[a][l] = accm[a][m[a]][l];
    }
    ap = 0; static Poly T1[125], T2[125], Yd[125], Zd[125], W[125]; Poly C[3][5][5];
    hub(hubs[0], hubs[1], -1, q0, T1); hub(hubs[2], hubs[3], +1, Q, T2);
    int base = ap; i64 total = 0;
    for (i64 cfg = 0; cfg < ncfg; cfg++) {
        ap = base; const i64 *pol = pols + 50 * cfg;
        for (int a = 0; a < 3; a++) chain(a, m[a], kinds + off[a], legs + off[a], mom, pol, accm[a], C[a]);
        for (int d = 0; d < 5; d++) for (int b = 0; b < 5; b++) for (int c = 0; c < 5; c++) {
            acc_clear(); for (int a = 0; a < 5; a++) acc_mul(T1[a * 25 + b * 5 + c], C[0][a][d]); Yd[d * 25 + b * 5 + c] = acc_out(); }
        for (int d = 0; d < 5; d++) for (int e = 0; e < 5; e++) for (int c = 0; c < 5; c++) {
            acc_clear(); for (int b = 0; b < 5; b++) acc_mul(Yd[d * 25 + b * 5 + c], C[1][b][e]); Zd[d * 25 + e * 5 + c] = acc_out(); }
        for (int d = 0; d < 5; d++) for (int e = 0; e < 5; e++) for (int c = 0; c < 5; c++) {
            int t = d * 25 + e * 5 + c; W[t].n = 0; if (!Zd[t].n) continue;
            acc_clear(); for (int f = 0; f < 5; f++) acc_mul(C[2][c][f], T2[d * 25 + e * 5 + f]); W[t] = acc_out(); }
        acc_clear();
        for (int t = 0; t < 125; t++) if (Zd[t].n && W[t].n) acc_mul(Zd[t], W[t]);
        i64 n = 0;
        for (int i = 0; i < hn; i++) { int s = hused[i]; if (hv[s]) { if (total + n >= cap) { acc_clear(); return -2; } oidx[total + n] = union_index(hk[s]); ocoefs[total + n] = hv[s]; n++; } }
        acc_clear(); counts[cfg] = n; total += n;
        if (overflow) return -1;
    }
    return total;
}

/* ---- the moment table on a list of monomials, from the three path-moment tables (see s2_fast_table.py) ---- */
static i64 MN[9][9][9], POW9[7]; static int tr_ready = 0; static const i64 *gX, *gmu[3];
static void tr_init(void) {
    i64 f[9], fi[9]; f[0] = 1; for (int i = 1; i < 9; i++) f[i] = f[i - 1] * i % P;
    for (int i = 0; i < 9; i++) { i64 r = 1, b = f[i], e = P - 2; while (e) { if (e & 1) r = r * b % P; b = b * b % P; e >>= 1; } fi[i] = r; }
    for (int n = 0; n < 9; n++) for (int a = 0; a <= n; a++) for (int b = 0; a + b <= n; b++) MN[n][a][b] = f[n] * fi[a] % P * fi[b] % P * fi[n - a - b] % P;
    POW9[0] = 1; for (int i = 1; i < 7; i++) POW9[i] = POW9[i - 1] * 9; tr_ready = 1;
}
static i64 tr_rec(const int *var, const int *ex, int nv, int pos, i64 xc, i64 k0, i64 k1, i64 k2) {
    if (pos == nv) { i64 w = gmu[0][k0]; if (!w) return 0; w = w * gmu[1][k1] % P; if (!w) return 0; w = w * gmu[2][k2] % P; return w * gX[xc] % P; }
    int v = var[pos], n = ex[pos], a = v / 5; i64 p = POW9[v % 5], sum = 0;
    for (int a0 = 0; a0 <= n; a0++) for (int a1 = 0; a0 + a1 <= n; a1++) {
        int a2 = n - a0 - a1, ka = (a == 0) ? a0 : (a == 1) ? a1 : a2;
        i64 r = tr_rec(var, ex, nv, pos + 1, xc + (n - ka) * POW9[a] + ka * POW9[3 + a], k0 + a0 * p, k1 + a1 * p, k2 + a2 * p);
        if (r) sum += MN[n][a0][a1] * r % P;
    }
    return sum % P;
}
void transport(const u64 *keys, i64 n, const i64 *X, const i64 *mu0, const i64 *mu1, const i64 *mu2, i64 *out) {
    if (!tr_ready) tr_init(); gX = X; gmu[0] = mu0; gmu[1] = mu1; gmu[2] = mu2;
    for (i64 t = 0; t < n; t++) {
        int var[15], ex[15], nv = 0; u64 k = keys[t];
        for (int v = 0; v < 15; v++) { int e = (int)((k >> (4 * v)) & 15); if (e) { var[nv] = v; ex[nv] = e; nv++; } }
        out[t] = tr_rec(var, ex, nv, 0, 0, 0, 0, 0);
    }
}
/* ---- values: sum over the terms of each numerator of coefficient times table entry ---- */
void contract(const int *idx, const i64 *coefs, const i64 *counts, i64 ncfg, const i64 *J, i64 *vals) {
    i64 pos = 0;
    for (i64 c = 0; c < ncfg; c++) { i64 s = 0; for (i64 t = 0; t < counts[c]; t++, pos++) s = (s + coefs[pos] * J[idx[pos]]) % P; vals[c] = s; }
}
