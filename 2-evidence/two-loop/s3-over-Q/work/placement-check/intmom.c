/* Common-denominator moments, exact integers. The slow arbitrary-precision
   callback handles a placement whose moment exceeds a checked wide operation. */
typedef __int128 W;
static int64_t ff[19],angular;
static int sizes[1<<20],number_sizes;
static int64_t hh[3][6][1288],nn[3][1288],dd[3][1288];
static int64_t xb[9][9][9],xx[9][9][9][9][9][9];
static int localbad;
static void list_sizes(int i,int left,int k){if(i==5){sizes[k]=++number_sizes;return;}for(int n=0;n<=left;n++)list_sizes(i+1,left-n,k+(n<<(4*i)));}
static int64_t odd(int n){int64_t a=1;for(int i=1;i<=n;i+=2)a*=i;return a;}
static void init_intmom(void){
    if(!number_sizes)list_sizes(0,8,0);
    ff[0]=1;for(int i=1;i<=18;i++)ff[i]=i*ff[i-1];
    memset(hh,128,sizeof(hh));memset(nn,128,sizeof(nn));memset(xx,128,sizeof(xx));
    angular=odd(27+2*mut_measure);
    for(int a=0;a<=8;a++)for(int b=0;b<=8-a;b++)for(int c=0;c<=8-a-b;c++){
        int i=5-lens[0]+a+mut_measure,j=5-lens[1]+b,k=5-lens[2]+c;
        xb[a][b][c]=angular/odd(2*(i+j+k)+1)*odd(2*i-1)*odd(2*j-1)*odd(2*k-1);
    }
}
#define UNSET INT64_C(-9187201950435737472)
static int64_t homogeneous(int a,int j,int k){
    if(!k)return 1;if(!j)return 0;
    int64_t *memo=&hh[a][j][sizes[k]];if(*memo!=UNSET)return *memo;
    int64_t v=homogeneous(a,j-1,k);
    for(int i=0;i<5;i++)if(((k>>(4*i))&15)&&prefix[a][j][i])v=add(v,mul(prefix[a][j][i],homogeneous(a,j,k-(1<<(4*i)))));
    return *memo=v;
}
static void getpath(int a,int k,int idx){
    if(nn[a][idx]!=UNSET)return;
    int d=0;int64_t m=1;
    for(int i=0;i<5;i++){int n=(k>>(4*i))&15;d+=n;m*=ff[n];}
    nn[a][idx]=mul(m,homogeneous(a,lens[a],k));dd[a][idx]=ff[lens[a]+d];
}
static int64_t xmixed(int a,int b,int c,int i,int j,int k){
    if(!(i+j+k))return xb[a][b][c];
    int64_t *v=&xx[a][b][c][i][j][k];if(*v!=UNSET)return *v;
    if(i)return *v=xmixed(a+1,b,c,i-1,j,k)-xmixed(a,b,c,i-1,j,k);
    if(j)return *v=xmixed(a,b+1,c,i,j-1,k)-xmixed(a,b,c,i,j-1,k);
    return *v=xmixed(a,b,c+1,i,j,k-1)-xmixed(a,b,c,i,j,k-1);
}
static int expb[3],xe[3],xd[3],yslots[8],ny;
static W sum_origins(int at){
    if(at==ny){
        int idx[3];int64_t den=1;W num=1;
        for(int a=0;a<3;a++){
            idx[a]=sizes[expb[a]];getpath(a,expb[a],idx[a]);int64_t n=nn[a][idx[a]];if(!n)return 0;
            den*=dd[a][idx[a]];if(__builtin_mul_overflow(num,(W)n,&num))localbad=1;
        }
        if(__builtin_mul_overflow(num,(W)(ff[18]/den),&num))localbad=1;
        if(__builtin_mul_overflow(num,(W)xmixed(xe[0],xe[1],xe[2],xd[0],xd[1],xd[2]),&num))localbad=1;
        return num;
    }
    int v=yslots[at],i=v%5,r=v/5,bit=1<<(4*i);W sum=0;
    for(int a=0;a<3;a++)if(support[a][i]){
        int *p=(a==r?xd:xe)+r;++*p;expb[a]+=bit;
        W part=sum_origins(at+1);if(__builtin_add_overflow(sum,part,&sum))localbad=1;
        expb[a]-=bit;--*p;
    }
    return sum;
}
static int scaled_digits(Key k,int32_t *out){
    ny=0;localbad=0;
    for(int i=0;i<15;i++)for(int n=(k>>(4*i))&15;n;n--){if(ny==8)abort();yslots[ny++]=i;}
    W val=sum_origins(0);
    if(localbad)return supply(k,out);
    for(int i=0;i<DIGITS;i++){out[i]=val%BASE;val/=BASE;}
    return val!=0;
}

