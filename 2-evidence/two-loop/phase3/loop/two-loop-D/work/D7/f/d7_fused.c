/* Track D, INSTR-D-0007 (D7.1): fused four-index kernel for [P2P2] in tau-space (Clifford basis E_A, |A| <= 5, 1024 elements).
   S = sum_{free slots} sum_C om_C tau_C(G_mu X^{nu rho} G_sig) tau_C(G_rho Y^{sig mu} G_nu)   mod p,
   summed over a batch of P terms stored innermost (the term coefficients are folded into Y by the caller).
   X: (nnu, nrho, 1024, P), Y: (nsig, nmu, 1024, P), uint32 values in [0, p), p < 2^21.
   Slot flags gmu, gsig, grho, gnu: 1 = sandwich gamma present (index summed over 0..10; the matching line index of the other side
   is free, dim 11), 0 = no gamma (the matching line index was contracted by the caller, dim 1).
   Sandwich maps (no materialisation): tau_C(Gamma^a M) = i^eR[a][C] tau(M)_{iR[a][C]},  tau_C(M Gamma^a) = i^eL[a][C] tau(M)_{iL[a][C]};
   hence tau_C(Gamma^mu M Gamma^sig) = i^(eR[mu][C] + eL[sig][C']) tau(M)_{iL[sig][C']},  C' = iR[mu][C].
   omp[e][C] = om_C * i^e mod p.   Exactness: x*y < 2^40, P*2^40 < 2^64 for P < 2^24; one reduction per C; acc < 1024*2^41.
   Build: gcc -O3 -shared -fPIC -o d7_fused.so d7_fused.c */
#include <stdint.h>
#include <stdlib.h>
typedef int64_t i64; typedef uint64_t u64; typedef uint32_t u32;
static void smap(int ga, int a, int gb, int b, const i64 *iL, const i64 *eL, const i64 *iR, const i64 *eR, i64 *idx, i64 *ex) {
    for (int C = 0; C < 1024; C++) {
        i64 i = C, e = 0;
        if (ga) { e += eR[a*1024 + i]; i = iR[a*1024 + i]; }
        if (gb) { e += eL[b*1024 + i]; i = iL[b*1024 + i]; }
        idx[C] = i; ex[C] = e & 3;
    }
}
#ifndef PF
#define PF 4
#endif
/* v3: several points at once.  X: (nnu, nrho, 1024, NPT, P), Y: (nsig, nmu, 1024, NPT, P); out[NPT] (mod p).
   The sandwich maps and weight classes are point-independent, so the index work is shared by the NPT points; buckets are
   per (class, point), contiguous in the point index, and flushed (reduced mod p) before they can exceed 2^63. */
void fused4(const u32 *X, const u32 *Y, i64 NPT, i64 P, i64 gmu, i64 gsig, i64 grho, i64 gnu,
            const i64 *iL, const i64 *eL, const i64 *iR, const i64 *eR, const i64 *omp, const i64 *grade, i64 p, i64 *out) {
    int nmu = gmu ? 11 : 1, nsig = gsig ? 11 : 1, nrho = grho ? 11 : 1, nnu = gnu ? 11 : 1;
    i64 S = NPT*P;
    i64 *bi = malloc(sizeof(i64)*121*1024), *be = malloc(sizeof(i64)*121*1024);
    i64 *ai = malloc(sizeof(i64)*121*1024), *ae = malloc(sizeof(i64)*121*1024);
    u64 *bucket = calloc(24*NPT, sizeof(u64)); i64 *acc = calloc(NPT, sizeof(i64));
    i64 cw[24];
    for (int gr = 0; gr < 6; gr++) for (int e = 0; e < 4; e++) {
        cw[gr*4 + e] = 0;
        for (int C = 0; C < 1024; C++) if (grade[C] == gr) { cw[gr*4 + e] = omp[e*1024 + C]; break; }
    }
    for (int mu = 0; mu < nmu; mu++) for (int sg = 0; sg < nsig; sg++) {
        i64 *ix = bi + (mu*nsig + sg)*1024, *ex = be + (mu*nsig + sg)*1024;
        smap(gmu, mu, gsig, sg, iL, eL, iR, eR, ix, ex);
        for (int C = 0; C < 1024; C++) { ix[C] *= S; ex[C] += 4*grade[C]; }
    }
    for (int rh = 0; rh < nrho; rh++) for (int nu = 0; nu < nnu; nu++) {
        i64 *ix = ai + (rh*nnu + nu)*1024;
        smap(grho, rh, gnu, nu, iL, eL, iR, eR, ix, ae + (rh*nnu + nu)*1024);
        for (int C = 0; C < 1024; C++) ix[C] *= S;
    }
    i64 lim = ((i64)1 << 23)/(P > 0 ? P : 1), cnt = 0;        /* C-iterations before a flush: cnt*P*2^40 < 2^63 */
    for (int nu = 0; nu < nnu; nu++) for (int rh = 0; rh < nrho; rh++) {
        const u32 *Xb = X + (i64)(nu*nrho + rh)*1024*S;
        const i64 *ami = ai + (rh*nnu + nu)*1024, *ame = ae + (rh*nnu + nu)*1024;
        for (int mu = 0; mu < nmu; mu++) for (int sg = 0; sg < nsig; sg++) {
            const u32 *Yb = Y + (i64)(sg*nmu + mu)*1024*S;
            const i64 *bmi = bi + (mu*nsig + sg)*1024, *bme = be + (mu*nsig + sg)*1024;
            if (cnt + 1024 > lim) {
                for (int k = 0; k < 24; k++) for (i64 q = 0; q < NPT; q++) if (bucket[k*NPT + q]) {
                    acc[q] = (acc[q] + cw[k]*(i64)(bucket[k*NPT + q] % (u64)p)) % p; bucket[k*NPT + q] = 0; }
                cnt = 0;
            }
            cnt += 1024;
            for (int C = 0; C < 1024; C++) {
                const u32 *xv = Xb + bmi[C], *yv = Yb + ami[C];
                if (C + PF < 1024) {                               /* software prefetch PF iterations ahead (irregular gathers) */
                    const char *xp = (const char *)(Xb + bmi[C + PF]), *yp = (const char *)(Yb + ami[C + PF]);
                    for (i64 l = 0; l < S*4; l += 64) { __builtin_prefetch(xp + l); __builtin_prefetch(yp + l); }
                }
                u64 *bk = bucket + (4*(bme[C] >> 2) + (((bme[C] & 3) + ame[C]) & 3))*NPT;
                if (P == 1) { for (i64 q = 0; q < NPT; q++) bk[q] += (u64)xv[q]*(u64)yv[q]; }
                else for (i64 q = 0; q < NPT; q++) {
                    u64 t = 0; const u32 *xq = xv + q*P, *yq = yv + q*P;
                    for (i64 r = 0; r < P; r++) t += (u64)xq[r]*(u64)yq[r];
                    bk[q] += t;
                }
            }
        }
    }
    for (int k = 0; k < 24; k++) for (i64 q = 0; q < NPT; q++) if (bucket[k*NPT + q])
        acc[q] = (acc[q] + cw[k]*(i64)(bucket[k*NPT + q] % (u64)p)) % p;
    for (i64 q = 0; q < NPT; q++) out[q] = acc[q];
    free(bi); free(be); free(ai); free(ae); free(bucket); free(acc);
}
/* pack: out (M1, 1024, NPT, P) uint32 = srcs[r] (M1, NPT, 1024) int64 (non-negative) mod p, for r < P.
   Reads P*NPT contiguous streams, writes contiguously (replaces a strided numpy scatter). */
void pack(const i64 **srcs, i64 P, i64 M1, i64 NPT, i64 p, u32 *out) {
    for (i64 m = 0; m < M1; m++) for (i64 D = 0; D < 1024; D++) {
        u32 *o = out + ((m*1024 + D)*NPT)*P;
        for (i64 q = 0; q < NPT; q++) for (i64 r = 0; r < P; r++)
            { u64 v = (u64)srcs[r][(m*NPT + q)*1024 + D]; o[q*P + r] = (u32)(v < (u64)p ? v : v % (u64)p); }
    }
}
