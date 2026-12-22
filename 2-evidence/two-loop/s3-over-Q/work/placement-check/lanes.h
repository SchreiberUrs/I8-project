/* Evaluate eight fixture rows with the same contraction structure. Every
   polynomial coefficient operation is checked against signed 32-bit range. */
#define LANES 8
typedef int32_t V __attribute__((vector_size(32)));
typedef int64_t EightLong __attribute__((vector_size(64)));
static V vc(long s){return (V){s,s,s,s,s,s,s,s};}
static int live(V a){uint64_t t[4];memcpy(t,&a,sizeof(t));return (t[0]|t[1]|t[2]|t[3])!=0;}
static V vp(V a,V b){
    EightLong wide=__builtin_convertvector(a,EightLong)*__builtin_convertvector(b,EightLong);
    V c=__builtin_convertvector(wide,V);
    if(live(__builtin_convertvector(wide!=__builtin_convertvector(c,EightLong),V)))abort();
    return c;
}
static V va(V a,V b){V c=a+b;if(live(((a^c)&(b^c))<0))abort();return c;}
static V vn(V a){if(live(a==INT32_MIN))abort();return -a;}
static V vs(V a,int s){if(!s)return vc(0);if(s==1)return a;if(s==-1)return vn(a);return vp(a,vc(s));}
static __int128 lane_total[LANES][DIGITS];
static void integrate_lanes(Key k,V c){
    unsigned pos=bucket(k);while(mkeys[pos]&&mkeys[pos]!=k+1)pos=(pos+1)&(HS-1);
    if(!mkeys[pos]){if(++mused>HS*0.8||scaled_digits(k,digits[pos]))abort();mkeys[pos]=k+1;}
    for(int j=0;j<DIGITS;j++)if(digits[pos][j])for(int i=0;i<LANES;i++)
        lane_total[i][j]+=(int64_t)c[i]*digits[pos][j];
    /* At most 16*HS terms per row, each digit product below 2^61. */
}
static void finish_lanes(int o,int row,int nrows){
    for(int i=0;i<LANES && row+i<nrows;i++){memcpy(total,lane_total[i],sizeof(total));finish_exact(o,row+i);}
    memset(lane_total,0,sizeof(lane_total));
}

