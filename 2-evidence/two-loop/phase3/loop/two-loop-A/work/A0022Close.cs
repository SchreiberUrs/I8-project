using System;
using System.IO;
using System.Collections.Generic;
using System.Linq;

// Each bit in a filter is an attainable open quantum-line weight, never a count.
class A22Close {
    const string Species="HCSvw";
    static string word; static int k,N,full,n,off; static bool ward,tight,dressed; static List<int>[] profiles;
    static int hp,hm,noSingleton;
    static HashSet<string> support=new HashSet<string>();
    static string SupportKey(int sign,int a,int b,int[] x,int[] y){return k+":"+sign+":"+a+":"+b+":"+string.Join(",",x)+":"+string.Join(",",y);}
    static int[,] q; static int[,] ext; static int[] pop;
    static int[][][] W; static int[][] vec;
    static Dictionary<string,Transfer> transitions=new Dictionary<string,Transfer>();
    static Dictionary<string,bool> endpoints=new Dictionary<string,bool>();
    static Transfer[,,] edge; static long[][][] contacts;
    static void Controls(){
        foreach(string p in new[]{"",".."})foreach(string f in new[]{"STOP","PAUSE"})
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
                if(pop[m]<=n-2)for(int a=0;a<3;a++){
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
    static bool Local(int a,int b,int c,int m,out int d){
        if(!dressed)return Profile(a,b,c,m,ext[m,0],ext[m,1],ext[m,2],true,out d);
        d=-1;int raw=Hist(m);
        foreach(var v in profiles[m]){
            int u;if(Profile(a,b,c,m,v/100,v/10%10,v%10,v==raw,out u))d=Math.Max(d,u);
        }
        return d>=0;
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
            if(Fits(q[m,0]+A[i][0]+B[j][0],q[m,1]+A[i][1]+B[j][1],q[m,2]+A[i][2]+B[j][2],d) && (sg==0||support.Contains(SupportKey(sg,a,b,A[i],B[j]))))t.rows[i]|=post[j];
        transitions.Add(key,t);return t;
    }
    static bool Vertex(int a,int b,int c,int m,int d){
        string key=Key(a,b,c,m,d);bool ok;if(endpoints.TryGetValue(key,out ok))return ok;
        foreach(var x in W[a])foreach(var y in W[b])foreach(var z in W[c]){
            if(Fits(q[m,0]+x[0]+y[0]+z[0],q[m,1]+x[1]+y[1]+z[1],q[m,2]+x[2]+y[2]+z[2],d)){endpoints[key]=true;return true;}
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
    static long[] Calculate(int[][] weights){
        Setup(weights);var P=Paths(0,3);var F=Paths(3,5);var C=new long[27][];var G=new long[12][];
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++)C[Index(a,b,c,3)]=Cubic(a,b,c);
        for(int a=0;a<3;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++)G[Index(a,b,c,2)]=Cubic(3+b,3+c,a);
        long p=Total(C,P,null,3,false),f=Total(G,P,F,2,true),tr=0,cy=0,rev=0,both=0,fg=0;
        for(int a=0;a<3;a++){
            cy+=Top(C[Index(a,a,a,3)],C[Index(a,a,a,3)]);
            for(int b=0;b<3;b++){
                if(C[Index(a,a,b,3)][0]!=0)both+=Flat(b)[full];
                for(int c=0;c<3;c++){
                    tr+=Top(Con(C[Index(a,a,b,3)],P[b][c]),C[Index(a,a,c,3)]);
                    if(C[Index(a,b,c,3)][0]!=0)rev+=Top(Con(Flat(a),Flat(b)),Flat(c));
                }
            }
            for(int b=0;b<2;b++)if(G[Index(a,b,b,2)][0]!=0)fg+=Flat(a)[full];
        }
        long bare=P[1][1][full]+contacts[1][1][full];p=p+3*tr+2*cy+rev+3*both-18*bare;f=f+fg-bare;
        if(p%12!=0||f%2!=0||bare%2!=0||p<0||f<0)throw new Exception("Burnside "+p+" "+f+" "+bare);
        return new[]{p/12,f/2,bare/2};
    }
    struct Grid : IEquatable<Grid> {
        public ulong lo,hi;
        public Grid(ulong l,ulong h){lo=l;hi=h;}
        public bool Empty(){return (lo|hi)==0;}
        public bool Over(Grid x){return ((lo&x.lo)|(hi&x.hi))!=0;}
        public bool Equals(Grid x){return lo==x.lo&&hi==x.hi;}
        public override bool Equals(object o){return o is Grid&&Equals((Grid)o);}
        public override int GetHashCode(){unchecked{return (int)(lo^(lo>>32)^((hi^(hi>>32))*2654435761UL));}}
        public void Set(int b){if(b<64)lo|=1UL<<b;else hi|=1UL<<(b-64);}
    }
    class AxisMove {
        Grid[] masks=new Grid[9];int stride;
        Dictionary<Grid,Grid> cache=new Dictionary<Grid,Grid>();
        public AxisMove(Transfer t,int axis){
            stride=axis==0?1:axis==1?5:25;
            for(int b=0;b<125;b++){
                int i=b/stride%5;if(i>=t.rows.Length)continue;
                for(int j=0;j<5;j++)if((t.rows[i]&(1UL<<j))!=0)masks[4+j-i].Set(b);
            }
        }
        public Grid Apply(Grid g){
            Grid v;if(cache.TryGetValue(g,out v))return v;
            ulong l=0,h=0;
            for(int i=0;i<9;i++){
                ulong a=g.lo&masks[i].lo,b=g.hi&masks[i].hi;if((a|b)==0)continue;
                int s=(i-4)*stride;
                if(s>63){h|=a<<(s-64);}
                else if(s>0){l|=a<<s;h|=(b<<s)|(a>>(64-s));}
                else if(s==0){l|=a;h|=b;}
                else if(s>=-63){l|=(a>>(-s))|(b<<(64+s));h|=b>>(-s);}
                else{l|=b>>(-s-64);}
            }
            v=new Grid(l,h);cache.Add(g,v);return v;
        }
    }
    static int Index3(int a,int b,int c){return 25*a+5*b+c;}
    static Grid End(int a,int b,int c,int m,bool fp,bool back){
        int d;bool ok=fp?Local(back?c:b,back?b:c,a,m,out d):Local(a,b,c,m,out d);var g=new Grid(0,0);
        if(!ok)return g;
        for(int i=0;i<W[a].Length;i++)for(int j=0;j<W[b].Length;j++)for(int l=0;l<W[c].Length;l++)
            if(Fits(q[m,0]+W[a][i][0]+W[b][j][0]+W[c][l][0],0,0,d))g.Set(i+5*j+25*l);
        return g;
    }
    static void Put(Dictionary<Grid,long>[,] A,int m,int t,Grid g,long count){
        if(g.Empty())return;
        Dictionary<Grid,long> x=A[m,t];if(x==null){x=new Dictionary<Grid,long>();A[m,t]=x;}
        long u;x.TryGetValue(g,out u);x[g]=u+count;
    }
    static Transfer FreeT(int a){
        var t=new Transfer{rows=new ulong[W[a].Length]};
        for(int i=0;i<W[a].Length;i++)for(int j=0;j<W[a].Length;j++)
            if(Fits(W[a][i][0]+W[a][j][0],0,0,(a==2||a==4)?1:0))t.rows[i]|=1UL<<j;
        return t;
    }
    static long Closed(bool fp,out long gridStates){
        if(k!=1)throw new Exception("one normal Cartan");
        var start=new Dictionary<Grid,long>[N,125];var R=new Grid[N,125];var triples=new List<int[]>();
        for(int a=0;a<3;a++)for(int b=(fp?3:0);b<(fp?5:3);b++)for(int c=(fp?3:0);c<(fp?5:3);c++){
            int ix=Index3(a,b,c);triples.Add(new[]{a,b,c});
            for(int m=0;m<N;m++){Put(start,m,ix,End(a,b,c,m,fp,false),1);R[full^m,ix]=End(a,b,c,m,fp,true);}
        }
        long answer=0;gridStates=0;
        for(int ax=0;ax<3;ax++){
            Controls();var moves=new Dictionary<Transfer,AxisMove>();var free=new AxisMove[5];
            var step=new AxisMove[5,5,N];
            for(int j=0;j<5;j++){
                free[j]=new AxisMove(FreeT(j),ax);
                for(int b=0;b<5;b++)for(int m=1;m<N;m++){
                    var t=edge[j,b,m];if(t==null)continue;
                    AxisMove v;if(!moves.TryGetValue(t,out v)){v=new AxisMove(t,ax);moves.Add(t,v);}step[j,b,m]=v;
                }
            }
            int stride=ax==0?25:ax==1?5:1;var next=new Dictionary<Grid,long>[N,125];
            for(int m=0;m<N;m++)foreach(int[] x in triples){
                int ix=Index3(x[0],x[1],x[2]);var s=start[m,ix];if(s==null)continue;
                foreach(var kv in s)Put(next,m,ix,free[x[ax]].Apply(kv.Key),kv.Value);start[m,ix]=null;
            }
            for(int m=0;m<N;m++){
                foreach(int[] x in triples){
                    int ix=Index3(x[0],x[1],x[2]),j=x[ax];var s=next[m,ix];if(s==null)continue;
                    gridStates+=s.Count;
                    if(ax==2)foreach(var kv in s)if(kv.Key.Over(R[m,ix]))answer+=kv.Value;
                    for(int b=(j<3?0:3);b<(j<3?3:5);b++)for(int sub=full^m;sub>0;sub=(sub-1)&(full^m)){
                        var t=step[j,b,sub];if(t==null)continue;
                        int dest=ix+(b-j)*stride;
                        foreach(var kv in s)Put(next,m|sub,dest,t.Apply(kv.Key),kv.Value);
                    }
                    if(ax==2)next[m,ix]=null;
                }
            }
            start=next;
        }
        return answer;
    }
    static long[] Whole(int[][] ws){
        long[] broad=Calculate(ws);var P=Paths(0,3);var F=Paths(3,5);var C=new long[27][];var G=new long[12][];
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++)C[Index(a,b,c,3)]=Cubic(a,b,c);
        for(int a=0;a<3;a++)for(int b=0;b<2;b++)for(int c=0;c<2;c++)G[Index(a,b,c,2)]=Cubic(3+b,3+c,a);
        long ip=Total(C,P,null,3,false),ig=Total(G,P,F,2,true),ns,nf,cp=Closed(false,out ns),cg=Closed(true,out nf);
        if(cp>ip||cg>ig)throw new Exception("nonmonotone");
        // Discount only labeled removals outside the raw grouped subfamily. Other Burnside fixed terms retain their original ceilings.
        long grouped=broad[2],dp=Math.Max(0,ip-cp-36*grouped)/12,dg=Math.Max(0,ig-cg-2*grouped)/2;
        return new[]{broad[0]-dp,broad[1]-dg,grouped,broad[0],broad[1],ip,cp,ig,cg,ns,nf};
    }
    static void Main(){
        string line;int oldk=-1;while((line=Console.ReadLine())!=null){
            Controls();var t=line.Split(' ');
            if(t[0]=="@"){support.Add(t[1]);continue;}
            word=t[1];var mode=t[2].Split('_');dressed=mode[0]=="dressed";ward=dressed||mode[0]=="ward";tight=t[3]=="tight";off=int.Parse(t[4]);
            hp=mode.Length>1?int.Parse(mode[1]):0;hm=mode.Length>2?int.Parse(mode[2]):0;noSingleton=mode.Length>3?int.Parse(mode[3]):0;
            if((hp|hm)!=0 && support.Count==0)throw new Exception("missing hard-form Hessian support");
            k=t.Length-5;if(k<1||k>3)throw new Exception("axis count");
            if(k!=oldk){Weights();transitions.Clear();endpoints.Clear();oldk=k;}
            var weights=t.Skip(5).Select(v=>v.Split(',').Select(int.Parse).ToArray()).ToArray();
            if(weights.Any(v=>v.Length!=word.Length))throw new Exception("label count");
            var r=Whole(weights);Console.WriteLine(t[0]+" "+string.Join(" ",r));Console.Out.Flush();
        }
    }
}
