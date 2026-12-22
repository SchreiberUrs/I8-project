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
                if((m&frozen)==0 && (pop[m]<=n-2 || (pop[m]==n-1 && ((full^m)&off)!=0)))for(int a=0;a<3;a++){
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
            if(c<0 && Math.Abs(total)==2 && x!=0 && y!=0)return false;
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
    static long[] Calculate(int[][] weights){
        Setup(weights);var P=Paths(0,3);var F=Paths(3,5);var C=new long[27][];var G=new long[12][];
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++)C[Index(a,b,c,3)]=Cubic(a,b,c);
        for(int a=0;a<3;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++)G[Index(a,b,c,2)]=Cubic(3+b,3+c,a);
        var p=OccupiedTotal(C,P,null,3,false);var f=OccupiedTotal(G,P,F,2,true);
        var identity=new long[N];identity[0]=1;
        for(int a=0;a<3;a++){
            FixedThree(p,C[Index(a,a,a,3)],identity,C[Index(a,a,a,3)],false,2);
            for(int b=0;b<3;b++){
                if(C[Index(a,a,b,3)][0]!=0)p[1]+=3*Flat(b)[full];
                for(int c=0;c<3;c++){
                    FixedThree(p,C[Index(a,a,b,3)],P[b][c],C[Index(a,a,c,3)],false,3);
                    if(C[Index(a,b,c,3)][0]!=0)FixedThree(p,Flat(a),Flat(b),Flat(c),true,1);
                }
            }
            for(int b=0;b<2;b++)if(G[Index(a,b,b,2)][0]!=0)f[1]+=Flat(a)[full];
        }
        long bare=P[1][1][full]+contacts[1][1][full];bare=0;
        var result=new long[25];if(bare%2!=0)throw new Exception("grouped parity");result[24]=bare/2;
        for(int j=0;j<12;j++){
            if(p[j]%12!=0||f[j]%2!=0||p[j]<0||f[j]<0)throw new Exception("cell Burnside "+j+" "+p[j]+" "+f[j]);
            result[j]=p[j]/12;result[12+j]=f[j]/2;
        }
        return result;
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





