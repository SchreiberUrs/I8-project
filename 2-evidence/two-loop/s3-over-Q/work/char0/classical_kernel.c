/* Exact orbit-sum evaluator, with checked integer arithmetic. An overflow flag sends
   the one affected graph or feature row to Python's arbitrary-precision fallback. */
#include <stdint.h>
#include <stddef.h>
#include <limits.h>
#include <string.h>
typedef int64_t Z;
static int plus(Z a,Z b,Z *r){return __builtin_add_overflow(a,b,r);}
static int times(Z a,Z b,Z *r){return __builtin_mul_overflow(a,b,r);}

/* The deterministic feature map uses Laplace expansion over the last axis.
   The index tables are supplied in lexicographic order by the Python driver. */
int features(int n,int nv,const Z *cols,const Z *vec,const int *sizes,
             const int32_t *indices,const int32_t *prev,Z *out){
    Z prevbuf[2002]={1},next[2002];
    size_t off=0;
    for(int k=1;k<=5;k++){
        for(int r=0;r<sizes[k];r++){
            Z s=0;
            for(int i=0;i<k;i++){
                size_t a=off+(size_t)r*k+i;
                Z x;
                if(times(cols[5*indices[a]+k-1],prevbuf[prev[a]],&x))return 1;
                if((i+k-1)&1){if(__builtin_sub_overflow(s,x,&s))return 1;}
                else if(plus(s,x,&s))return 1;
            }
            next[r]=s;
        }
        memcpy(prevbuf,next,sizes[k]*sizeof(Z));off+=(size_t)sizes[k]*k;
    }
    memcpy(out,prevbuf,sizes[5]*sizeof(Z));
    for(int i=0;i<nv;i++)for(int j=0;j<n;j++){
        Z s=0;
        for(int k=0;k<5;k++){Z x;if(times(vec[i*5+k],cols[j*5+k],&x)||plus(s,x,&s))return 1;}
        out[sizes[5]+i*n+j]=s;
    }
    return 0;
}
void graphs(int ng,int stride,const int32_t *start,const int32_t *endrun,const int16_t *words,
            const Z *features,Z *out,uint8_t *overflow){
    for(int i=0;i<ng;i++){
        int stop=start[i+1];Z s=0;overflow[i]=0;
        for(int t=start[i];t<stop;){
            const int16_t *p=words+(size_t)t*stride;
            Z v=features[p[1]];
            if(!v){t=endrun[t];continue;}
            int bad=times(v,(Z)p[0],&v);
            for(int j=2;j<stride && v&&!bad;j++)bad=times(v,features[p[j]],&v);
            if(bad||plus(s,v,&s)){overflow[i]=1;break;}
            t++;
        }
        out[i]=s;
    }
}
