/* Exact signed sparse-polynomial coefficients, with overflow checks.
   Moments have one common rational denominator. Python supplies the signed
   base-2^30 digits of each distinct scaled moment once per placement. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef int64_t F;
typedef uint64_t Key;
static F add(F a,F b){F c;if(__builtin_add_overflow(a,b,&c))abort();return c;}
static F neg(F a){F c;if(__builtin_sub_overflow((F)0,a,&c))abort();return c;}
static F mul(F a,F b){F c;if(__builtin_mul_overflow(a,b,&c))abort();return c;}
static F field(int a){return a;}
static Key unit(int i){return (Key)1<<(4*i);}
static int lens[3],prefix[3][6][5],support[3][5],mut_measure;
#define HS (1u<<20)
#define DIGITS 7
#define BASE ((int64_t)1<<30)
static unsigned bucket(Key k){k^=k>>30;k*=UINT64_C(0xbf58476d1ce4e5b9);k^=k>>27;k*=UINT64_C(0x94d049bb133111eb);return (k^(k>>31))&(HS-1);}
static Key mkeys[HS];static int mused;
static int32_t digits[HS][DIGITS];
static int (*supply)(Key,int32_t*);
static __int128 total[DIGITS];
static int64_t results[2][262][DIGITS];
void exact_setup(int (*fn)(Key,int32_t*)){supply=fn;}
const int64_t *exact_results(void){return &results[0][0][0];}
#include "intmom.c"
#ifdef SLOW_MOMENTS
#define geometry_digits supply
#else
#define geometry_digits scaled_digits
#endif
static void measure_init(void){init_intmom();memset(total,0,sizeof(total));memset(results,0,sizeof(results));}
static void exact_term(Key k,F coeff){
    unsigned pos=bucket(k);while(mkeys[pos]&&mkeys[pos]!=k+1)pos=(pos+1)&(HS-1);
    if(!mkeys[pos]){
        if(++mused>HS*0.8||geometry_digits(k,digits[pos])){fprintf(stderr,"exact moment conversion failed\n");abort();}
        mkeys[pos]=k+1;
    }
    for(int i=0;i<DIGITS;i++){
        __int128 v=(__int128)coeff*digits[pos][i];if(__builtin_add_overflow(total[i],v,&total[i]))abort();
    }
}
static void finish_exact(int o,int row){
    for(int i=0;i<DIGITS-1;i++){
        results[o][row][i]=total[i]%BASE;total[i+1]+=total[i]/BASE;
    }
    if(total[DIGITS-1]<INT64_MIN||total[DIGITS-1]>INT64_MAX)abort();
    results[o][row][DIGITS-1]=(int64_t)total[DIGITS-1];memset(total,0,sizeof(total));
}



