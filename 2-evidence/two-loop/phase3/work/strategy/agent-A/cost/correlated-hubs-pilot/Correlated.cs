using System;
using System.IO;
using System.Collections.Generic;
using System.Linq;

// Each bit in a filter is an attainable open quantum-line weight, never a count.
class A22Flow {
    const string Species="HCSvw";
    static string word; static int k,N,full,n,off; static bool ward,tight,dressed; static List<int>[] profiles;
    static int hp,hm,noSingleton,frozen;
    static HashSet<string> support=new HashSet<string>();
    static string SupportKey(int sign,int a,int b,int[] x,int[] y){return k+":"+sign+":"+a+":"+b+":"+string.Join(",",x)+":"+string.Join(",",y);}
    static int[,] q; static int[,] ext; static int[] pop;
    static int[][][] W; static int[][] vec;
    static Dictionary<string,Transfer> transitions=new Dictionary<string,Transfer>();
    static Dictionary<string,bool> endpoints=new Dictionary<string,bool>();
    static Transfer[,,] edge; static long[][][] contacts;
    static void Controls(){
        foreach(string p in new[]{"","..","../.."})foreach(string f in new[]{"STOP","PAUSE"})
            if(File.Exists(Path.Combine(p,f)))throw new Exception("worker control file");
    }
    static int[][] Distinct(IEnumerable<int[]> a){
        var d=new Dictionary<string,int[]>();foreach(var v in a)d[string.Join(",",v)]=v;return d.Values.ToArray();
    }
    static int[] Add(int[] a,int[] b){return new[]{a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
    static int Norm(int[] a){return Math.Abs(a[0])+Math.Abs(a[1])+Math.Abs(a[2]);}
    static void Weights(){
        var v=new List<int[]>();for(int i=0;i<k;i++)foreach(int s in new[]{-2,2}){int[] t=new int[3];t[i]=s;v.Add(t);}
        while(v.Count<11)v.Add(new int[3]);vec=Distinct(v);
        var spin=new List<int[]>();for(int i=0;i<(1<<k);i++){var t=new int[3];for(int j=0;j<k;j++)t[j]=((i>>j)&1)*2-1;spin.Add(t);}
        var h=new List<int[]>();var c=new List<int[]>();
        for(int i=0;i<v.Count;i++)for(int j=i;j<v.Count;j++){
            h.Add(Add(v[i],v[j]));if(i<j)for(int l=j+1;l<v.Count;l++)c.Add(Add(Add(v[i],v[j]),v[l]));
        }
        W=new[]{Distinct(h),Distinct(c),Distinct(from a in v from b in spin select Add(a,b)),vec,spin.ToArray()};
        if(W.Any(w=>w.Length>63))throw new Exception("weight overflow");
    }
    static bool Profile(int a,int b,int c,int m,int h,int f,int s,bool raw,out int d){
        bool fp=a>=3;int C0=f,H0=h,S0=s;
        foreach(var x in new[]{a,b,c}){if(x==0)h++;else if(x==1)f++;else if(x==2)s++;}
        bool ok=fp?(a==3&&b==3?h==1&&f+s==0:a!=b?s==1&&f==0:(h>=1&&f+s==0)||(f==1&&s==0)||(f==0&&s==2)):
            (f+s==0&&h>=3)||(f==2&&s==0&&h>=1)||(f==3&&h+s==0)||(f==0&&s==2&&h>=1)||(f==1&&s==2)||(f==0&&s==4);
        d=fp?(ward?2-(s+(a==4?1:0)+(b==4?1:0))/2:2):2-s/2;
        if(c<0&&pop[m]==1&&(m&noSingleton)!=0)return false;
        if(raw&&(m&(hp|hm))!=0){
            int sg=(m&hp)!=0?1:-1;
            // All aligned extreme H are the same null dyad. The Pauli and gamma-trace maps in this blade direction vanish.
            if((m&(sg==1?hm:hp))==0 && C0==1 && S0==0 && H0>0 && q[m,0]==sg*(2+4*H0)){
                if(c<0&&((a==2&&b==2)||(a==4&&b==4)))return false;
                if(c<0&&((a==0&&b==1)||(a==1&&b==0))&&H0>=2)return false;
            }
            if(!fp&&C0==2&&S0==0&&(pop[m&hp]==2||pop[m&hm]==2)&&h<=2)return false;
        }
        if(tight && raw && (m&off)==0){
            if(fp&&a==4&&b==4){if(!ward)d=Math.Max(0,1-s/2);if(c<0&&H0>0&&C0+S0==0&&(H0==1||Math.Abs(q[m,0])>2))return false;}
            if(!fp&&c<0&&a==b&&(a==1||a==2)&&H0>=2&&C0+S0==0&&Math.Abs(q[m,0])==4*H0)return false;
        }
        if(ward)d-=Math.Min(C0,2);
        return ok&&d>=0&&(c>=0||m>0);
    }
    static int Hist(int m){return ext[m,0]*100+ext[m,1]*10+ext[m,2];}
    static bool Physical(int h,int f,int s){
        return (f+s==0&&h>=3)||(f==2&&s==0&&h>=1)||(f==3&&h+s==0)||(f==0&&s==2&&h>=1)||(f==1&&s==2)||(f==0&&s==4);
    }
    static void Profiles(){
        var current=new List<int>[N];profiles=new List<int>[N];profiles[0]=new List<int>{0};
        int[] marks={100,10,1};
        for(int m=1;m<N;m++){
            int bit=m&-m;var ds=new HashSet<int>();current[m]=new List<int>();
            if(m==bit){current[m].Add(Hist(m));ds.Add(Hist(m));}
            else{
                int rem=m^bit;
                for(int sub=(rem-1)&rem;;sub=(sub-1)&rem){
                    int b=sub|bit;foreach(int u in current[b])foreach(int v in profiles[m^b])ds.Add(u+v);
                    if(sub==0)break;
                }
                if((m&frozen)==0 && pop[m]<=n-2)for(int a=0;a<3;a++){
                    if(!W[a].Any(v=>v[0]==q[m,0]&&v[1]==q[m,1]&&v[2]==q[m,2]))continue;
                    bool exists=false;foreach(int v in ds){int z=v+marks[a];
                        if(Physical(z/100,z/10%10,z%10)){exists=true;break;}
                    }
                    if(exists)current[m].Add(marks[a]);
                }
                foreach(int v in current[m])ds.Add(v);
            }
            profiles[m]=ds.ToList();
        }
    }
    static bool Local(int a,int b,int c,int m,out int code){
        int[] ceilings={-1,-1,-1,-1,-1};int raw=Hist(m);
        if(!dressed)Classify(a,b,c,m,raw,raw,ceilings);
        else foreach(var v in profiles[m])Classify(a,b,c,m,v,raw,ceilings);
        code=0;for(int j=4;j>=0;j--)code=4*code+ceilings[j]+1;
        if(code!=0 && tight && a==3 && b==3 && c<0 && pop[m]==1 && (m&off)==0 && raw==100)code|=1024; return code!=0;
    }
    static void Classify(int a,int b,int c,int m,int v,int raw,int[] ceilings){
        int d,h=v/100,nc=v/10%10,ns=v%10;
        if(!Profile(a,b,c,m,h,nc,ns,v==raw,out d))return;
        if(tight && a==3 && b==3 && c<0)d=Math.Min(d,1);
        if(tight && c<0 && nc+ns==0 && h>=2 && a==b && (a==1 || a==2) && Math.Abs(q[m,0])==4*h)return;
        if(tight && a==4 && b==4){
            if(c<0)d=0;
            if(c==0 && (nc>0 || ns>0))d=0;
        }

        int category=0;
        if(a<3){
            int allC=nc+(a==1?1:0)+(b==1?1:0)+(c==1?1:0);
            int allS=ns+(a==2?1:0)+(b==2?1:0)+(c==2?1:0);
            if(a==0 && b==0 && c<0 && allC+allS==0)category=4; else if(allC==3)category=2;
            else if(allC>0)category=1;
            // In the RS kinetic term a derivative on a vector-spinor
            // enters through its antisymmetrized coordinate derivative.
            // A virtual metric can also carry a spin-connection derivative.
            else if(allS==2 && a!=0 && b!=0 && c!=0)category=3;
        }
        ceilings[category]=Math.Max(ceilings[category],d);
    }
    static void Limit(int weight,int cap,ref int lo,ref int hi){
        lo+=Math.Max(-2,-cap-weight);hi+=Math.Min(2,cap-weight);
    }
    static bool VertexBudget(int a,int b,int c,int m,int x,int y,int z,int code){
        if(k!=1)throw new Exception("single-axis exterior test");
        int total=q[m,0]+x+y+z,dg=code%4-1,df=(code/4)%4-1,dc=(code/16)%4-1,ds=(code/64)%4-1;
        int de=(code/256)%4-1;
        if(tight && a==3 && b==3){
            if((code&1024)!=0 && Math.Abs(total)==2 && x!=0 && y!=0)return false;
            if(c==0 && m==0 && Math.Abs(total)==4 && x*total<=0 && y*total<=0)return false;
        }
        if(de>=0 && Fits(total,0,0,de)){
            bool longA=x*total<0,longB=y*total<0;
            if(Math.Abs(total)==4 ? !(longA||longB) : Math.Abs(total)==2 ? !(longA&&longB) : true)return true;
        }
        bool gravityGauge=false;
        if(dg>=0 && Fits(total,0,0,dg) && !gravityGauge)return true;
        int lo=0,hi=0;
        if(df>=0||dc>=0){
            if(a==1)Limit(x,2,ref lo,ref hi);if(b==1)Limit(y,2,ref lo,ref hi);if(c==1)Limit(z,2,ref lo,ref hi);
            if(lo<=-total && -total<=hi){
                if(df>=0 && Fits(total,0,0,df))return true;
                if(dc>=0 && Fits(total,0,0,dc)){
                    // Three CS input potentials, including an external root if present.
                    int ext=c<0?q[m,0]:0;
                    int plus=(x>0?1:0)+(y>0?1:0)+(z>0?1:0)+(ext>0?1:0);
                    int minus=(x<0?1:0)+(y<0?1:0)+(z<0?1:0)+(ext<0?1:0);
                    if(plus<=1 && minus<=1)return true;
                }
            }
        }
        if(ds<0 || !Fits(total,0,0,ds))return false;
        if(a==2 && b==2 && c<0 && Math.Abs(total)==2 && (x*total==-6 || y*total==-6))return false;
        lo=0;hi=0;if(a==2)Limit(x,3,ref lo,ref hi);if(b==2)Limit(y,3,ref lo,ref hi);if(c==2)Limit(z,3,ref lo,ref hi);
        return lo<=-total && -total<=hi;
    }
    static string Key(int a,int b,int c,int m,int d){
        return a+","+b+","+c+","+q[m,0]+","+q[m,1]+","+q[m,2]+","+d;
    }
    static bool Fits(int x,int y,int z,int d){
        return (x%2==0 && y%2==0 && z%2==0 && Math.Abs(x)+Math.Abs(y)+Math.Abs(z)<=2*d);
    }
    class Transfer {
        public ulong[] rows;Dictionary<ulong,ulong> cache=new Dictionary<ulong,ulong>();
        public ulong Map(ulong mask) {
            ulong result;if(cache.TryGetValue(mask,out result))return result;
            result=0;for(int j=0;j<rows.Length;j++)if((mask&(1UL<<j))!=0)result|=rows[j];
            cache.Add(mask,result);return result;
        }
    }
    static Transfer Relation(int a,int b,int m,int d){
        int sg=pop[m]==1?((m&hp)!=0?1:((m&hm)!=0?-1:0)):0;
        string key=Key(a,b,-1,m,d)+":"+sg;Transfer t;if(transitions.TryGetValue(key,out t))return t;
        var A=W[a];var B=W[b];var post=new ulong[B.Length];t=new Transfer{rows=new ulong[A.Length]};
        for(int j=0;j<B.Length;j++)for(int l=0;l<B.Length;l++){
            var y=Add(B[j],B[l]);if(Fits(y[0],y[1],y[2],(b==2||b==4)?1:0))post[j]|=1UL<<l;
        }
        for(int i=0;i<A.Length;i++)for(int j=0;j<B.Length;j++)
            if(VertexBudget(a,b,-1,m,A[i][0],B[j][0],0,d) && (sg==0||support.Contains(SupportKey(sg,a,b,A[i],B[j]))))t.rows[i]|=post[j];
        transitions.Add(key,t);return t;
    }
    static bool Vertex(int a,int b,int c,int m,int d){
        string key=Key(a,b,c,m,d);bool ok;if(endpoints.TryGetValue(key,out ok))return ok;
        foreach(var x in W[a])foreach(var y in W[b])foreach(var z in W[c]){
            if(VertexBudget(a,b,c,m,x[0],y[0],z[0],d)){endpoints[key]=true;return true;}
        }
        endpoints[key]=false;return false;
    }
    static void Setup(int[][] weights){
        n=word.Length;N=1<<n;full=N-1;pop=new int[N];q=new int[N,3];ext=new int[N,3];
        for(int m=1;m<N;m++){
            int b=m&-m,idx=0;while((1<<idx)!=b)idx++;int p=m^b;pop[m]=1+pop[p];
            for(int j=0;j<3;j++){q[m,j]=q[p,j]+(j<k?weights[j][idx]:0);ext[m,j]=ext[p,j]+(Species[j]==word[idx]?1:0);}
        }
        if(dressed)Profiles();
        edge=new Transfer[5,5,N];contacts=new long[5][][];
        for(int a=0;a<5;a++){
            contacts[a]=new long[5][];
            for(int b=0;b<5;b++){
                contacts[a][b]=new long[N];if((a>=3)!=(b>=3))continue;
                for(int m=1;m<N;m++){int d;if(Local(a,b,-1,m,out d)){
                    Transfer t=Relation(a,b,m,d);if(t.rows.Any(z=>z!=0)){edge[a,b,m]=t;contacts[a][b][m]=1;}
                }}
            }
        }
    }
    static long[][][] Paths(int start,int end){
        var p=new long[end-start][][];
        for(int a=start;a<end;a++){
            Controls();p[a-start]=new long[end-start][];for(int b=start;b<end;b++)p[a-start][b-start]=new long[N];
            var state=new Dictionary<ulong,long>[N,end-start];state[0,a-start]=new Dictionary<ulong,long>{{(1UL<<W[a].Length)-1,1}};
            for(int used=0;used<N;used++)for(int cur=start;cur<end;cur++){
                var src=state[used,cur-start];if(src==null)continue;long sum=0;foreach(var entry in src)sum+=entry.Value;
                p[a-start][cur-start][used]=sum;int remaining=full^used;
                for(int m=remaining;m>0;m=(m-1)&remaining)for(int b=start;b<end;b++){
                    var t=edge[cur,b,m];if(t==null)continue;
                    Dictionary<ulong,long> dest=state[used|m,b-start];
                    foreach(var kv in src){
                        ulong v=t.Map(kv.Key);if(v==0)continue;
                        if(dest==null){dest=new Dictionary<ulong,long>();state[used|m,b-start]=dest;}
                        long u;dest.TryGetValue(v,out u);dest[v]=checked(u+kv.Value);
                    }
                }
                state[used,cur-start]=null;
            }
        }
        return p;
    }
    static long[] Con(long[] a,long[] b){
        var r=new long[N];
        for(int m=0;m<N;m++){long v=0;int s=m;while(true){v+=a[s]*b[m^s];if(s==0)break;s=(s-1)&m;}r[m]=v;}
        return r;
    }
    static long Top(long[] a,long[] b){long z=0;for(int m=0;m<N;m++)z+=a[m]*b[full^m];return z;}
    static long[] Cubic(int a,int b,int c){
        var r=new long[N];for(int m=0;m<N;m++){int d;if(Local(a,b,c,m,out d)&&Vertex(a,b,c,m,d))r[m]=1;}return r;
    }
    static long[] Flat(int a){var v=(long[])contacts[a][a].Clone();v[0]=1;return v;}
    static int Index(int a,int b,int c,int g){return (a*g+b)*g+c;}
    static long Total(long[][] A,long[][][] P,long[][][] F,int g,bool fp){
        var T=A;var dims=new[]{3,g,g};
        for(int i=0;i<3;i++){
            var V=new long[T.Length][];
            for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
                var ix=new[]{a,b,c};int dest=ix[i],o=Index(a,b,c,g);var r=new long[N];
                for(int j=0;j<dims[i];j++){
                    ix[i]=j;var x=T[Index(ix[0],ix[1],ix[2],g)];
                    var y=i==0||!fp?P[j][dest]:i==1?F[dest][j]:F[j][dest];
                    var h=Con(x,y);for(int m=0;m<N;m++)r[m]+=h[m];
                }
                V[o]=r;
            }
            T=V;
        }
        long z=0;for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++)
            z+=Top(T[Index(a,b,c,g)],A[fp?Index(a,c,b,g):Index(a,b,c,g)]);
        return z;
    }
    // Index is four times the number of occupied cubic hubs plus the occupied paths.
    static long[][] EmptyTable(int d){
        var v=new long[d][];for(int i=0;i<d;i++)v[i]=new long[N];return v;
    }
    static long[] OccupiedTotal(long[][] A,long[][][] P,long[][][] F,int g,bool fp){
        var outp=new long[12];int[] dims={3,g,g};
        for(int left=0;left<2;left++){
            var t=new long[1][][];t[0]=EmptyTable(A.Length);
            for(int i=0;i<A.Length;i++)for(int m=0;m<N;m++)if((m!=0)==(left==1))t[0][i][m]=A[i][m];
            for(int i=0;i<3;i++){
                var next=new long[i+2][][];
                for(int degree=0;degree<=i+1;degree++)next[degree]=EmptyTable(A.Length);
                for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
                    var ix=new[]{a,b,c};int dest=ix[i],o=Index(a,b,c,g);
                    for(int j=0;j<dims[i];j++){
                        ix[i]=j;int origin=Index(ix[0],ix[1],ix[2],g);
                        var y=i==0||!fp?P[j][dest]:i==1?F[dest][j]:F[j][dest];
                        if(y[0]!=(j==dest?1:0))throw new Exception("empty-path control");
                        for(int degree=0;degree<=i;degree++){
                            var x=t[degree][origin];var empty=next[degree][o];var filled=next[degree+1][o];
                            for(int s=0;s<N;s++)if(x[s]!=0){
                                if(j==dest)empty[s]+=x[s];
                                int rest=full^s;
                                for(int u=rest;u>0;u=(u-1)&rest)filled[s|u]+=x[s]*y[u];
                            }
                        }
                    }
                }
                t=next;
            }
            for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
                var right=A[fp?Index(a,c,b,g):Index(a,b,c,g)];
                for(int degree=0;degree<=3;degree++){
                    var x=t[degree][Index(a,b,c,g)];outp[4*left+degree]+=x[full]*right[0];
                    for(int m=1;m<N;m++)outp[4*(left+1)+degree]+=x[full^m]*right[m];
                }
            }
        }
        return outp;
    }
    static void FixedThree(long[] t,long[] x,long[] y,long[] z,bool reflected,long multiplicity){
        for(int s=0;s<N;s++)if(x[s]!=0){
            int rem=full^s,u=rem;while(true){
                int v=rem^u;int hubs=(s==0?0:1)+(v==0?0:1);
                int key=reflected?hubs+(u==0?0:1):4*hubs+(u==0?0:1);
                t[key]+=multiplicity*x[s]*y[u]*z[v];if(u==0)break;u=(u-1)&rem;
            }
        }
    }
    // Index weight states of each of the three incident lines at the same cubic.
    struct Hub {public int a,b,c;public ulong x,y,z;}
    struct Counts {public long c0,c1,c2,c3;
        public void Add(Counts v,long f){c0+=f*v.c0;c1+=f*v.c1;c2+=f*v.c2;c3+=f*v.c3;}
        public void Shift(Counts v,long f){c1+=f*v.c0;c2+=f*v.c1;c3+=f*v.c2;}
        public long Get(int i){return i==0?c0:i==1?c1:i==2?c2:c3;}
    }
    static ulong Whole(int a){return (1UL<<W[a].Length)-1;}
    static ulong FreeProp(int a,ulong mask){
        ulong r=0;for(int i=0;i<W[a].Length;i++)if((mask&(1UL<<i))!=0)for(int j=0;j<W[a].Length;j++)
            if(Fits(W[a][i][0]+W[a][j][0],0,0,a==2||a==4?1:0))r|=1UL<<j;
        return r;
    }
    static List<Hub>[] Hubs(int g,bool fp){
        var v=new List<Hub>[N];for(int m=0;m<N;m++)v[m]=new List<Hub>();
        for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
            int s=fp?3+b:a,t=fp?3+c:b,u=fp?a:c;
            for(int m=0;m<N;m++){
                int d;if(!Local(s,t,u,m,out d))continue;ulong x=0,y=0,z=0;
                for(int i=0;i<W[s].Length;i++)for(int j=0;j<W[t].Length;j++)for(int k0=0;k0<W[u].Length;k0++)
                    if(VertexBudget(s,t,u,m,W[s][i][0],W[t][j][0],W[u][k0][0],d)){
                        x|=1UL<<i;y|=1UL<<j;z|=1UL<<k0;
                    }
                if((x!=0)!=Vertex(s,t,u,m,d))throw new Exception("marginal/nonempty cubic mismatch");
                if(x!=0)v[m].Add(new Hub{a=a,b=fp?3+b:b,c=fp?3+c:c,x=fp?z:x,y=fp?x:y,z=fp?y:z});
            }
        }
        return v;
    }
    static Dictionary<int,Dictionary<ulong,long>[,]> reach;
    static Dictionary<ulong,long>[,] Reach(int a,ulong initial){
        int key=64*a+(int)initial;Dictionary<ulong,long>[,] dp;
        if(reach.TryGetValue(key,out dp))return dp;
        int lo=a>=3?3:0,hi=a>=3?5:3;
        dp=new Dictionary<ulong,long>[N,5];dp[0,a]=new Dictionary<ulong,long>{{initial,1}};
        for(int u=0;u<N;u++)for(int s=lo;s<hi;s++){
            var entry=dp[u,s];if(entry==null)continue;int rem=full^u;
            for(int m=rem;m>0;m=(m-1)&rem)for(int t=lo;t<hi;t++){
                var tr=edge[s,t,m];if(tr==null)continue;
                foreach(var kv in entry){
                    ulong z=tr.Map(kv.Key);if(z==0)continue;var dest=dp[u|m,t];
                    if(dest==null)dest=dp[u|m,t]=new Dictionary<ulong,long>();
                    long old;dest.TryGetValue(z,out old);dest[z]=old+kv.Value;
                }
            }
        }
        reach[key]=dp;return dp;
    }
    static int[,] plain;static List<long[]> records;static Dictionary<int,int> chosen;static ulong[,] free;
    static int Mode(int a,int b,ulong left,ulong right){
        int def=plain[a,b];ulong x=free[a,(int)left];
        if(x==Whole(a)&&right==Whole(b))return def;
        int key=((a*5+b)*64+(int)x)*64+(int)right,id;
        if(chosen.TryGetValue(key,out id))return id;
        var dp=Reach(a,x);var v=new long[N];var prev=records[def];bool smaller=false;
        for(int m=0;m<N;m++){
            var hit=dp[m,b];if(hit!=null)foreach(var h in hit)if((h.Key&right)!=0)v[m]+=h.Value;
            if(v[m]>prev[m])throw new Exception("increased path count");if(v[m]<prev[m])smaller=true;
        }
        if(smaller){id=records.Count;records.Add(v);}else id=def;chosen[key]=id;
        if(id>=4096)throw new Exception("path id overflow");return id;
    }
    static Dictionary<long,Counts> pairs,triples;
    static Counts PairCount(int a,int b,int r){
        if(a>b){int j=a;a=b;b=j;}
        long key=(((long)a<<12|((long)b))<<9)|((long)r);Counts z;
        if(pairs.TryGetValue(key,out z))return z;
        var f=records[a];var h=records[b];
        if(r==0)z.c0=f[0]*h[0];else{
            z.c1=f[0]*h[r]+h[0]*f[r];
            for(int s=(r-1)&r;s!=0;s=(s-1)&r)z.c2+=f[s]*h[r^s];
        }
        if(pairs.Count>240000)pairs.Clear();pairs[key]=z;return z;
    }
    static Counts Three(int a,int b,int c,int r){
        if(a>b){int i=a;a=b;b=i;}if(b>c){int i=b;b=c;c=i;}if(a>b){int i=a;a=b;b=i;}
        long key=((((((long)a<<12)|((long)b))<<12)|((long)c))<<9)|((long)r);Counts z;
        if(triples.TryGetValue(key,out z))return z;
        var v=records[c];if(v[0]!=0)z.Add(PairCount(a,b,r),v[0]);
        for(int s=r;s>0;s=(s-1)&r)if(v[s]!=0)z.Shift(PairCount(a,b,r^s),v[s]);
        if(triples.Count>300000)triples.Clear();triples[key]=z;return z;
    }
    // One bit per ordered pair of weights. A path word has exactly one Boolean relation.
    static Dictionary<uint,long>[,] PathRelations(int a){
        var dp=new Dictionary<uint,long>[N,5];
        uint start=0;for(int j=0;j<W[a].Length;j++)start|=(uint)FreeProp(a,1UL<<j)<<(5*j);
        dp[0,a]=new Dictionary<uint,long>{{start,1}};
        var memo=new Dictionary<Transfer,Dictionary<uint,uint>>();
        for(int u=0;u<N;u++)for(int s=a<3?0:3;s<(a<3?3:5);s++){
            var f=dp[u,s];if(f==null)continue;int rem=full^u;
            for(int m=rem;m!=0;m=(m-1)&rem)for(int t=a<3?0:3;t<(a<3?3:5);t++){
                Transfer tr=edge[s,t,m];if(tr==null)continue;
                Dictionary<uint,uint> tab;if(!memo.TryGetValue(tr,out tab)){tab=new Dictionary<uint,uint>();memo.Add(tr,tab);}
                foreach(var e in f){
                    uint value;if(!tab.TryGetValue(e.Key,out value)){
                        value=0;for(int i=0;i<W[a].Length;i++)value|=(uint)tr.Map((e.Key>>(5*i))&31)<<(5*i);
                        tab[e.Key]=value;
                    }
                    if(value==0)continue;var d=dp[u|m,t];if(d==null){d=new Dictionary<uint,long>();dp[u|m,t]=d;}
                    long count;d.TryGetValue(value,out count);d[value]=count+e.Value;
                }
            }
        }
        foreach(var e in memo)e.Value.Clear();
        return dp;
    }
    static Dictionary<int,Dictionary<uint,long>[,]> rels;
    static Dictionary<uint,long>[,] Relations(int a){
        Dictionary<uint,long>[,] d;if(!rels.TryGetValue(a,out d)){d=PathRelations(a);rels[a]=d;}return d;
    }
    class Coupling{
        public uint[,] last=new uint[25,25];
        Dictionary<ulong,uint> cache=new Dictionary<ulong,uint>();
        public uint Accept(uint x,uint y){
            ulong key=((ulong)x<<25)|y;uint mask;if(cache.TryGetValue(key,out mask))return mask;
            mask=0;for(int i=0;i<25;i++)if((x&(1U<<i))!=0)for(int j=0;j<25;j++)if((y&(1U<<j))!=0)mask|=last[i,j];
            cache[key]=mask;return mask;
        }
    }
    static List<int[]> HubTriples(Hub h,int m,bool fp){
        int a=fp?h.b:h.a,b=fp?h.c:h.b,c=fp?h.a:h.c;
        int code;var v=new List<int[]>();if(!Local(a,b,c,m,out code))return v;
        for(int x=0;x<W[a].Length;x++)for(int y=0;y<W[b].Length;y++)for(int z=0;z<W[c].Length;z++)
            if(VertexBudget(a,b,c,m,W[a][x][0],W[b][y][0],W[c][z][0],code))v.Add(fp?new[]{z,x,y}:new[]{x,y,z});
        return v;
    }
    static Counts Correlate(Hub p,Hub q0,int lm,int rm,int rest,bool fp,int v0,int v1,int v2){
        Counts removed=new Counts();
        if((lm|rm)!=0)return removed;
        var acc=new Coupling();
        var L=HubTriples(p,lm,fp);var R=HubTriples(q0,rm,fp);
        foreach(var u in L)foreach(var v in R){
            int k0=5*u[0]+v[0],k1=fp?5*v[2]+u[1]:5*u[1]+v[1],k2=5*u[2]+(fp?v[1]:v[2]);
            acc.last[k0,k1]|=1U<<k2;
        }
        var D0=Relations(p.a);var D1=Relations(fp?q0.c:p.b);var D2=Relations(p.c);
        int end0=q0.a,end1=fp?p.b:q0.b,end2=fp?q0.b:q0.c;
        for(int s=rest;;s=(s-1)&rest){
            if(records[v0][s]!=0){
                int rem=rest^s;
                for(int t=rem;;t=(t-1)&rem){
                    int u=rem^t;int occupied=(s!=0?1:0)+(t!=0?1:0)+(u!=0?1:0);
                    long old=records[v0][s]*records[v1][t]*records[v2][u];
                    if(occupied>=2 && old!=0){
                        var A=D0[s,end0];var B=D1[t,end1];var C=D2[u,end2];long survived=0;
                        if(A==null||B==null||C==null)throw new Exception("missing path relation histogram");
                        foreach(var x in A)foreach(var y in B){
                            uint mask=acc.Accept(x.Key,y.Key);if(mask==0)continue;
                            foreach(var z in C){
                                bool hit=(mask&z.Key)!=0;
                                if(n<=5){bool direct=false;foreach(var a in L)foreach(var b in R){
                                    int i=5*a[0]+b[0],j=fp?5*b[2]+a[1]:5*a[1]+b[1],k=5*a[2]+(fp?b[1]:b[2]);
                                    if((x.Key&(1U<<i))!=0&&(y.Key&(1U<<j))!=0&&(z.Key&(1U<<k))!=0)direct=true;
                                }if(hit!=direct)throw new Exception("explicit endpoint triples");}
                                if(hit)survived+=x.Value*y.Value*z.Value;
                            }
                        }
                        if(survived>old)throw new Exception("joint support exceeds marginal count");
                        if(occupied==2)removed.c2+=old-survived;else removed.c3+=old-survived;
                    }
                    if(t==0)break;
                }
            }
            if(s==0)break;
        }
        return removed;
    }

    static long[] FullyJoined(long[][][] P,long[][][] F,int g,bool fp){
        var hubs=Hubs(g,fp);var previous=new long[12];var feasible=new long[12];
        var cc=new long[3*g*g][];for(int i=0;i<cc.Length;i++)cc[i]=new long[N];
        for(int l=0;l<N;l++){
            Controls();foreach(var h in hubs[l])cc[Index(h.a,h.b-(fp?3:0),h.c-(fp?3:0),g)][l]=1;
            int rem=full^l,r=rem;while(true){
                int rest=rem^r,cell=(l==0?0:4)+(r==0?0:4);Counts po=new Counts(),pr=new Counts();
                foreach(var p in hubs[l])foreach(var q0 in hubs[r]){
                    int p0=plain[p.a,q0.a],p1=fp?plain[q0.c,p.b]:plain[p.b,q0.b],p2=fp?plain[p.c,q0.b]:plain[p.c,q0.c];
                    Counts old=Three(p0,p1,p2,rest);if((old.c0|old.c1|old.c2|old.c3)==0)continue;
                    int v0=Mode(p.a,q0.a,p.x,q0.x);
                    int v1=fp?Mode(q0.c,p.b,q0.z,p.y):Mode(p.b,q0.b,p.y,q0.y);
                    int v2=fp?Mode(p.c,q0.b,p.z,q0.y):Mode(p.c,q0.c,p.z,q0.z);
                    Counts now=(p0==v0&&p1==v1&&p2==v2)?old:Three(v0,v1,v2,rest);
                    if(l==0 && r==0){
                         Counts dead=Correlate(p,q0,l,r,rest,fp,v0,v1,v2);
                         if(dead.c2>now.c2 || dead.c3>now.c3)throw new Exception("cell delta exceeds old");
                         now.c2-=dead.c2;now.c3-=dead.c3;
                     }
                     po.Add(old,1);pr.Add(now,1);
                }
                for(int i=0;i<4;i++){previous[cell+i]+=po.Get(i);feasible[cell+i]+=pr.Get(i);}
                if(r==0)break;r=(r-1)&rem;
            }
        }
        var ctrl=OccupiedTotal(cc,P,F,g,fp);int order=fp?2:12;
        for(int i=0;i<12;i++){
            if(previous[i]!=ctrl[i] || feasible[i]>previous[i])throw new Exception("labelled identity census "+i+" "+previous[i]+" "+ctrl[i]);
            previous[i]=i==1?0:(previous[i]-feasible[i]+order-1)/order;
        }
        return previous;
    }
    static long[] Calculate(int[][] weights){
        Setup(weights);rels=new Dictionary<int,Dictionary<uint,long>[,]>();var P=Paths(0,3);var F=Paths(3,5);plain=new int[5,5];records=new List<long[]>();
        chosen=new Dictionary<int,int>();reach=new Dictionary<int,Dictionary<ulong,long>[,]>();
        pairs=new Dictionary<long,Counts>();triples=new Dictionary<long,Counts>();free=new ulong[5,64];
        for(int a=0;a<5;a++){for(ulong x=1;x<=Whole(a);x++)free[a,(int)x]=FreeProp(a,x);
            for(int b=0;b<5;b++)if((a<3)==(b<3)){plain[a,b]=records.Count;records.Add(a<3?P[a][b]:F[a-3][b-3]);}
        }
        for(int s=0;s<5;s++){
            var table=Relations(s);
            for(int t=s<3?0:3;t<(s<3?3:5);t++)for(int m=0;m<N;m++){
                var hist=table[m,t];long v=hist==null?0:hist.Values.Sum();
                if(v!=(s<3?P[s][t][m]:F[s-3][t-3][m]))throw new Exception("path-word marginal identity");
            }
        }
        var p=FullyJoined(P,F,3,false);var f=FullyJoined(P,F,2,true);var outp=new long[25];
        Array.Copy(p,0,outp,0,12);Array.Copy(f,0,outp,12,12);return outp;
    }
    static void Main(){
        string line;int oldk=-1;while((line=Console.ReadLine())!=null){
            Controls();var t=line.Split(' ');
            if(t[0]=="@"){support.Add(t[1]);continue;}
            word=t[1];var mode=t[2].Split('_');dressed=mode[0]=="dressed";ward=dressed||mode[0]=="ward";tight=t[3]=="tight";off=int.Parse(t[4]);
            frozen=mode.Length>1?int.Parse(mode[1]):0;hp=0;hm=mode.Length>2?int.Parse(mode[2]):0;noSingleton=mode.Length>3?int.Parse(mode[3]):0;
            if((hp|hm)!=0 && support.Count==0)throw new Exception("missing hard-form Hessian support");
            k=t.Length-5;if(k<1||k>3)throw new Exception("axis count");
            if(k!=oldk){Weights();transitions.Clear();endpoints.Clear();oldk=k;}
            var weights=t.Skip(5).Select(v=>v.Split(',').Select(int.Parse).ToArray()).ToArray();
            if(weights.Any(v=>v.Length!=word.Length))throw new Exception("label count");
            var r=Calculate(weights);Console.WriteLine(t[0]+" "+string.Join(" ",r));Console.Out.Flush();
        }
    }
}





