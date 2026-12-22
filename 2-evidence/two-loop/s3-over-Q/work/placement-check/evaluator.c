/* Independent contraction of the written BF/J tensors over F_p. */
#ifdef EXACT_POLY
#include "exact_geometry.c"
#else
#include "geometry.c"
#endif
#ifdef PACKED
#include "lanes.h"
#else
#define LANES 1
typedef F V;
static V vc(int n){return field(n);}
static int live(V c){return c!=0;}
static V vp(V a,V b){return mul(a,b);}
static V va(V a,V b){return add(a,b);}
static V vn(V a){return neg(a);}
static V vs(V a,int n){return mul(a,field(n));}
#endif
typedef struct {Key k;V v;} Term;
typedef struct {Term *v;int n,cap;} Poly;
static Key skey[HS];static V sval[HS];static unsigned slots[HS],usedslots;
static void term(Key k,V v){
    if(!live(v))return;
    unsigned pos=bucket(k);
    while(skey[pos]&&skey[pos]!=k+1)pos=(pos+1)&(HS-1);
    if(!skey[pos]){if(usedslots==HS-1)abort();skey[pos]=k+1;slots[usedslots++]=pos;sval[pos]=v;}
    else sval[pos]=va(sval[pos],v);
}
static void pack(Poly *p){
    if(p->cap<(int)usedslots){p->cap=usedslots;free(p->v);p->v=aligned_alloc(32,p->cap*sizeof(Term));if(!p->v)abort();}
    p->n=0;for(unsigned j=0;j<usedslots;j++){unsigned s=slots[j];if(live(sval[s]))p->v[p->n++]=(Term){skey[s]-1,sval[s]};skey[s]=0;}
    usedslots=0;
}
static void product(const Poly *a,const Poly *b){
    for(int i=0;i<a->n;i++)for(int j=0;j<b->n;j++)
        term(a->v[i].k+b->v[j].k,vp(a->v[i].v,b->v[j].v));
}
static int eps[5][5][5][5][5];
static void epsilon_init(void){
    for(int i=0;i<3125;i++){
        int a[5],z=i,sign=1;
        for(int j=0;j<5;j++){a[j]=z%5;z/=5;for(int l=0;l<j;l++){if(a[l]==a[j])sign=0;if(a[l]>a[j])sign=-sign;}}
        eps[a[0]][a[1]][a[2]][a[3]][a[4]]=sign;
    }
}
static int legs[3][5],mom[10][5];static V pol[10][5];
static void linear_flow(int a,int edge,int i,V coefficient){
    if(live(coefficient)){term(unit(5*a+i),coefficient);term(0,vs(coefficient,prefix[a][edge][i]));}
}
static void chain_vertex(Poly M[25],int a,int j,int kind){
    int l=legs[a][j],*h=mom[l];V *v=pol[l];
    for(int i=0;i<5;i++)for(int k=0;k<5;k++){
        if(kind==0)term(0,va(vs(v[k],h[i]),vn(vs(v[i],h[k]))));
        if(kind==1)for(int t=0;t<5;t++){V c=vc(0);
            for(int u=0;u<5;u++)for(int w=0;w<5;w++)if(eps[i][u][w][t][k] && h[u])c=va(c,vs(v[w],-eps[i][u][w][t][k]*h[u]));
            linear_flow(a,j+1,t,c);
        }
        if(kind>=2){
            int sp=kind==2,mi=sp?i:k,gi=sp?k:i,edge=j+sp,s=sp?-1:1;
            linear_flow(a,edge,mi,vs(v[gi],s));
            if(mi==gi)for(int t=0;t<5;t++)linear_flow(a,edge,t,vs(v[t],-s));
        }
        pack(&M[5*i+k]);
    }
}
static void mm(Poly *out,const Poly *a,const Poly *b){
    for(int i=0;i<5;i++)for(int j=0;j<5;j++){for(int k=0;k<5;k++)product(&a[i*5+k],&b[k*5+j]);pack(&out[i*5+j]);}
}
static Poly chains[3][25],local[25],temp[25];
static void chain(int a,const int *kinds){
    Poly *C=chains[a];
    if(!lens[a]){for(int i=0;i<25;i++){term(0,vc(i%6==0));pack(&C[i]);}return;}
    chain_vertex(C,a,0,kinds[0]);
    for(int j=1;j<lens[a];j++){chain_vertex(local,a,j,kinds[j]);mm(temp,C,local);for(int i=0;i<25;i++){Poly t=C[i];C[i]=temp[i];temp[i]=t;}}
}
static void hub(Poly *H,int gamma,int right){
    for(int i=0;i<5;i++)for(int j=0;j<5;j++)for(int k=0;k<5;k++){
        int ix[3]={i,j,k};
        if(gamma==3){
            for(int u=0;u<5;u++)for(int w=0;w<5;w++){int s=eps[i][u][j][w][k];if(!s)continue;
                int b=right?prefix[1][lens[1]][u]:0,c=right?prefix[2][lens[2]][w]:0;
                term(unit(5+u)+unit(10+w),vc(s));term(unit(5+u),vc(s*c));term(unit(10+w),vc(s*b));term(0,vc(s*b*c));}
        }else{
            int r=gamma==0?1:0,t=gamma==2?1:2,n=ix[gamma],sg=right?1:-1;
            if(ix[t]==n)linear_flow(gamma,right?lens[gamma]:0,ix[r],vc(sg));
            if(ix[r]==n)linear_flow(gamma,right?lens[gamma]:0,ix[t],vc(-sg));
        }
        pack(&H[i*25+j*5+k]);
    }
}
static Poly hubs[2][4][125],buf[2][125];
static void transfer(const Poly *in,Poly *out,int a,int backward){
    int step=a==0?25:a==1?5:1;
    for(int i=0;i<125;i++){
        int newidx=i/step%5,base=i-newidx*step;
        for(int old=0;old<5;old++)product(&in[base+step*old],&chains[a][backward?newidx*5+old:old*5+newidx]);
        pack(&out[i]);
    }
}
static Poly scalar;
static F integral(const int *pat){
    int start=0;
    for(int a=0;a<3;a++){chain(a,pat+3+start);start+=lens[a];}
    /* Apply the shortest chains first to limit the intermediate support. */
    const Poly *v=hubs[0][pat[0]];int n=0;
    #if defined(PACKED) && !defined(CHAIN_FIRST)
    /* Meet across the last path. Its transpose acts on the right hub. */
    for(int a=0;a<2;a++)if(lens[a]){transfer(v,buf[n%2],a,0);v=buf[n%2];n++;}
    Poly *right=buf[n%2];transfer(hubs[1][pat[1]],right,2,1);
    for(int i=0;i<125;i++)product(&v[i],&right[i]);
#else
    for(int a=0;a<3;a++)if(lens[a]){transfer(v,buf[n%2],a,0);v=buf[n%2];n++;}
    for(int i=0;i<125;i++)product(&v[i],&hubs[1][pat[1]][i]);
#endif
    pack(&scalar);
#ifdef PACKED
    for(int j=0;j<scalar.n;j++)integrate_lanes(scalar.v[j].k,pat[2]==1?scalar.v[j].v:vn(scalar.v[j].v));
    return 0;
#elif defined(EXACT_POLY)
    for(int j=0;j<scalar.n;j++)exact_term(scalar.v[j].k,pat[2]==1?scalar.v[j].v:neg(scalar.v[j].v));
    return 0;
#else
    F sum=0;
    for(int j=0;j<scalar.n;j++)sum=add(sum,mul(scalar.v[j].v,moment(scalar.v[j].k)));
    return sum;
#endif
}
/* Inputs are fixed integer fixture data and independently enumerated colourings. */
void evaluate(const int *lengths,const int *placement,const int *h,const int *rows,
              int nrows,const int *patterns,int norient,int measure,int *out){
    epsilon_init();memcpy(mom,h,sizeof(mom));memcpy(lens,lengths,sizeof(lens));
    memset(mkeys,0,sizeof(mkeys));mused=0;
    memset(prefix,0,sizeof(prefix));memset(support,0,sizeof(support));
    int off=0;
    for(int a=0;a<3;a++)for(int j=0;j<lens[a];j++){
        int l=legs[a][j]=placement[off++];
        for(int t=0;t<5;t++){int v=prefix[a][j+1][t]=prefix[a][j][t]+mom[l][t];support[a][t]|=v!=0;}
    }
    mut_measure=measure;measure_init();
    for(int lr=0;lr<2;lr++)for(int g=0;g<4;g++)hub(hubs[lr][g],g,lr);
    for(int o=0;o<norient;o++){
        const int *block=patterns+o*53;int vec=block[0];
        for(int row=0;row<nrows;row+=LANES){
            for(int l=0;l<8;l++)for(int t=0;t<4;t++){
#ifdef PACKED
                V data=vc(0);
                for(int lane=0;lane<LANES && row+lane<nrows;lane++)data[lane]=rows[32*(row+lane)+4*l+t];
                pol[l][t]=data;
#else
                pol[l][t]=vc(rows[32*row+4*l+t]);
#endif
            }
            F val=0;
            for(int q=0;q<4;q++){memset(pol[8],0,2*5*sizeof(V));pol[8][q]=pol[9][q]=vc(1);
                if(vec==9)pol[9][4]=vc(mom[9][q]);
                for(int pattern=0;pattern<4;pattern++){
                    const int *pat=block+1+pattern*13;
                    F v=integral(pat);val=add(val,pat[2]==1?v:neg(v));
                }
            }
            out[o*nrows+row]=val;
#ifdef PACKED
            finish_lanes(o,row,nrows);
#elif defined(EXACT_POLY)
            finish_exact(o,row);
#endif
        }
    }
}





