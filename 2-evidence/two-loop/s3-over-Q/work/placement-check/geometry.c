/* Exact arithmetic for the normalized Schwinger functional. Included by evaluator.c. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef PRIME
#define PRIME 67108837
#endif
typedef uint32_t F;
typedef uint64_t Key;
static F add(F a,F b){ F c=a+b; return c>=PRIME?c-PRIME:c; }
static F neg(F a){return a?PRIME-a:0;}
static F mul(F a,F b){return (uint64_t)a*b%PRIME;}
static F field(int a){return (a%PRIME+PRIME)%PRIME;}
static F power(F a,int n){F b=1;while(n){if(n&1)b=mul(b,a);a=mul(a,a);n>>=1;}return b;}
static Key unit(int i){return (Key)1<<(4*i);}
static int lens[3],prefix[3][6][5],support[3][5],mut_measure;
static F fac[32],ifac[32],binom[10][10];
static F dc[3][6][65536],pm[3][65536]; /* compact index for 5-part exponents */
static unsigned short idx[1<<20];
static unsigned nkeys;
static void indices(int i,int left,int k){
    if(i==5){idx[k]=++nkeys;return;}
    for(int n=0;n<=left;n++) indices(i+1,left-n,k+(n<<(4*i)));
}
static F risinghalf(int k){F v=1;for(int j=0;j<k;j++)v=mul(v,2*j+1);return v;}
static F xbase[10][10][10], xm[10][10][10][10][10][10];
static void measure_init(void){
    if(!nkeys)indices(0,8,0);
    fac[0]=1;for(int i=1;i<32;i++)fac[i]=mul(fac[i-1],i);
    for(int i=0;i<32;i++)ifac[i]=power(fac[i],PRIME-2);
    for(int n=0;n<=8;n++)for(int k=0;k<=n;k++)binom[n][k]=mul(fac[n],mul(ifac[k],ifac[n-k]));
    memset(dc,255,sizeof(dc));memset(pm,255,sizeof(pm));memset(xm,255,sizeof(xm));
    for(int a=0;a<=8;a++)for(int b=0;b+a<=8;b++)for(int c=0;c+b+a<=8;c++){
        int i=5-lens[0]+a+mut_measure,j=5-lens[1]+b,k=5-lens[2]+c;
        F den=mul(4,risinghalf(i+j+k+1));
        xbase[a][b][c]=mul(mul(risinghalf(i),risinghalf(j)),mul(risinghalf(k),power(den,PRIME-2)));
    }
}
static F coeff(int a,int j,int k){
    if(!k)return 1;
    if(!j)return 0;
    F *m=&dc[a][j][idx[k]]; if(*m!=UINT32_MAX)return *m;
    F v=coeff(a,j-1,k);
    for(int i=0;i<5;i++)if(((k>>(4*i))&15)&&prefix[a][j][i])
        v=add(v,mul(field(prefix[a][j][i]),coeff(a,j,k-(1<<(4*i)))));
    return *m=v;
}
static F path_moment(int a,int k){
    F *m=&pm[a][idx[k]];if(*m!=UINT32_MAX)return *m;
    int d=0;F f=1;
    for(int i=0;i<5;i++){int n=(k>>(4*i))&15;d+=n;f=mul(f,fac[n]);}
    return *m=mul(coeff(a,lens[a],k),mul(f,ifac[lens[a]+d]));
}
/* Powers x_a^e (x_a-1)^d. Expanded by recurrence, independent of path moments. */
static F xmoment(int e0,int e1,int e2,int d0,int d1,int d2){
    if(!(d0+d1+d2))return xbase[e0][e1][e2];
    F *v=&xm[e0][e1][e2][d0][d1][d2];if(*v!=UINT32_MAX)return *v;
    if(d0) return *v=add(xmoment(e0+1,e1,e2,d0-1,d1,d2),neg(xmoment(e0,e1,e2,d0-1,d1,d2)));
    if(d1) return *v=add(xmoment(e0,e1+1,e2,d0,d1-1,d2),neg(xmoment(e0,e1,e2,d0,d1-1,d2)));
    return *v=add(xmoment(e0,e1,e2+1,d0,d1,d2-1),neg(xmoment(e0,e1,e2,d0,d1,d2-1)));
}
static int dest[3],offdiag[3],diag[3],var[8],degree;
static F distribute(int at){
    if(at==degree){
        F f=path_moment(0,dest[0]);
        if(f)f=mul(f,path_moment(1,dest[1]));
        if(f)f=mul(f,path_moment(2,dest[2]));
        return f?mul(f,xmoment(offdiag[0],offdiag[1],offdiag[2],diag[0],diag[1],diag[2])):0;
    }
    int v=var[at],r=v/5,i=v%5,bit=1<<(4*i); F sum=0;
    for(int a=0;a<3;a++)if(support[a][i]){
        int *ex=(r==a?diag:offdiag)+r;
        ++*ex;dest[a]+=bit;sum=add(sum,distribute(at+1));dest[a]-=bit;--*ex;
    }
    return sum;
}
#define HS (1u<<20)
static unsigned bucket(Key k){k^=k>>30;k*=UINT64_C(0xbf58476d1ce4e5b9);k^=k>>27;k*=UINT64_C(0x94d049bb133111eb);return (k^(k>>31))&(HS-1);}
static Key mkeys[HS];static F mvalues[HS];static int mused;
static F moment(Key key){
    unsigned pos=bucket(key);while(mkeys[pos]&&mkeys[pos]!=key+1)pos=(pos+1)&(HS-1);
    if(mkeys[pos])return mvalues[pos];
    if(++mused>HS*0.8){fprintf(stderr,"moment capacity exceeded\n");abort();}
    degree=0;for(int i=0;i<15;i++)for(int n=(key>>(4*i))&15;n;n--){if(degree==8)abort();var[degree++]=i;}
    mkeys[pos]=key+1;return mvalues[pos]=distribute(0);
}

