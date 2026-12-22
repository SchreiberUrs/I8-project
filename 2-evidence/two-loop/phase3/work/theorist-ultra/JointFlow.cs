using System;
using System.IO;
using System.Collections.Generic;
using System.Linq;

// Each bit in a filter is an attainable open quantum-line weight, never a count.
class A22Flow {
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
    // Hexagons on a parity sublattice. The six tight extrema are those of x,y,x+y.
    static long Pack(int lx,int ux,int ly,int uy,int ls,int us){
        return ((long)(64+lx))|((long)(64+ux)<<8)|((long)(64+ly)<<16)|
            ((long)(64+uy)<<24)|((long)(64+ls)<<32)|((long)(64+us)<<40);
    }
    static readonly long origin=Pack(0,0,0,0,0,0);
    static bool Closes(long p){
        return (p&255)<=64 && ((p>>8)&255)>=64 && ((p>>16)&255)<=64 &&
            ((p>>24)&255)>=64 && ((p>>32)&255)<=64 && ((p>>40)&255)>=64;
    }
    static void Inc<K>(Dictionary<K,long> t,K k0,long v){long z;t.TryGetValue(k0,out z);t[k0]=z+v;}
    static long Bounds(int a,int b,ulong matrix){
        int lx=10,ux=-10,ly=10,uy=-10,ls=10,us=-10;
        for(int i=0;i<W[a].Length;i++)for(int j=0;j<W[b].Length;j++)if((matrix&(1UL<<(5*i+j)))!=0){
            int x=W[a][i][0],y=W[b][j][0];
            lx=Math.Min(lx,x);ux=Math.Max(ux,x);ly=Math.Min(ly,y);uy=Math.Max(uy,y);
            ls=Math.Min(ls,x+y);us=Math.Max(us,x+y);
        }
        if(lx>ux)throw new Exception("empty path");
        for(int i=0;i<W[a].Length;i++)for(int j=0;j<W[b].Length;j++){
            int x=W[a][i][0],y=W[b][j][0];bool real=(matrix&(1UL<<(5*i+j)))!=0;
            if(real!=(lx<=x&&x<=ux&&ly<=y&&y<=uy&&ls<=x+y&&x+y<=us))throw new Exception("path polygon has hole");
        }
        return Pack(lx,ux,ly,uy,ls,us);
    }
    static ulong Compose(ulong matrix,Transfer t){
        ulong result=0;
        for(int i=0;matrix!=0;i++,matrix>>=5)result|=t.Map(matrix&31)<<(5*i);
        return result;
    }
    static Dictionary<long,long>[,,] allPaths;
    static void PathHulls(int start,int end,long[][][] refp){
        for(int a=start;a<end;a++){
            var mem=new Dictionary<ulong,long>[N,end];ulong initial=0;
            for(int i=0;i<W[a].Length;i++)for(int j=0;j<W[a].Length;j++)
                if(Fits(W[a][i][0]+W[a][j][0],0,0,(a==2||a==4)?1:0))initial|=1UL<<(5*i+j);
            mem[0,a]=new Dictionary<ulong,long>{{initial,1}};
            var boundsMemo=new Dictionary<ulong,long>[end];for(int b=start;b<end;b++)boundsMemo[b]=new Dictionary<ulong,long>();
            for(int used=0;used<N;used++)for(int cur=start;cur<end;cur++){
                var src=mem[used,cur];if(src==null){if(refp[a-start][cur-start][used]!=0)throw new Exception("lost path");continue;}
                var vals=new Dictionary<long,long>();long count=0;
                foreach(var entry in src){
                    long p;if(!boundsMemo[cur].TryGetValue(entry.Key,out p)){p=Bounds(a,cur,entry.Key);boundsMemo[cur][entry.Key]=p;}
                    Inc(vals,p,entry.Value);count+=entry.Value;
                }
                if(count!=refp[a-start][cur-start][used]||count!=refp[cur-start][a-start][used])throw new Exception("path count");
                allPaths[a,cur,used]=vals;
                for(int rem=full^used,m=rem;m!=0;m=(m-1)&rem)for(int b=start;b<end;b++){
                    var tr0=edge[cur,b,m];if(tr0==null)continue;
                    var dest=mem[used|m,b];
                    foreach(var e in src){
                        ulong v=Compose(e.Key,tr0);if(v==0)continue;
                        if(dest==null){dest=new Dictionary<ulong,long>();mem[used|m,b]=dest;}Inc(dest,v,e.Value);
                    }
                }
                mem[used,cur]=null;
            }
        }
    }
    static long OneEnd(int a,int b,int c,int m,bool fp,bool left){
        int d,x=fp?(left?3+c:3+b):a,y=fp?(left?3+b:3+c):b,z=fp?a:c;
        if(!Local(x,y,z,m,out d))throw new Exception("missing cubic");
        int l=q[m,0]-2*d,u=q[m,0]+2*d;
        return left?Pack(0,0,l,u,l,u):Pack(l,u,0,0,l,u);
    }
    static Dictionary<long,long>[,] StartEnd(long[][] A,int g,bool fp,bool left){
        var arr=new Dictionary<long,long>[A.Length,N];
        for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
            int ix=Index(a,b,c,g);var mask=A[left&&fp?Index(a,c,b,g):ix];
            for(int m=0;m<N;m++)if(mask[m]!=0)arr[ix,m]=new Dictionary<long,long>{{OneEnd(a,b,c,m,fp,left),1}};
        }
        return arr;
    }
    static Dictionary<long,long>[,] FoldPath(Dictionary<long,long>[,] old,int leg,int g,bool fp,bool fromLeft){
        var arr=new Dictionary<long,long>[3*g*g,N];var dims=new[]{3,g,g};int shift=fp&&leg>0?3:0;
        for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
            var ix=new[]{a,b,c};int dest=ix[leg],o=Index(a,b,c,g);
            for(int j=0;j<dims[leg];j++){
                ix[leg]=j;int prev=Index(ix[0],ix[1],ix[2],g);
                int first=shift+(fromLeft?dest:j),last=shift+(fromLeft?j:dest);
                for(int i=0;i<N;i++){
                    var u=old[prev,i];if(u==null)continue;
                    for(int cx=full^i,m=cx;;m=(m-1)&cx){
                        var v=allPaths[first,last,m];
                        if(v!=null){
                            var d=arr[o,i|m];if(d==null){d=new Dictionary<long,long>();arr[o,i|m]=d;}
                            foreach(var x in u)foreach(var y in v)Inc(d,x.Key+y.Key-origin,x.Value*y.Value);
                        }
                        if(m==0)break;
                    }
                }
            }
        }
        return arr;
    }
    static long OneLongLoss(long[][] A,int g,bool fp){
        long bad=0;var dims=new[]{3,g,g};
        for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
            int oi=Index(a,b,c,g);if(A[oi][0]==0)continue;
            long right=OneEnd(a,b,c,0,fp,false);
            for(int leg=0;leg<3;leg++)for(int j=0;j<dims[leg];j++){
                int[] left=new[]{a,b,c},orig=new[]{a,b,c};left[leg]=j;
                if(A[fp?Index(left[0],left[2],left[1],g):Index(left[0],left[1],left[2],g)][0]==0)continue;
                long basePoly=right+OneEnd(left[0],left[1],left[2],0,fp,true)-origin;
                Dictionary<long,long> path=null;
                for(int i=0;i<3;i++){
                    int shift=fp&&i>0?3:0;var v=allPaths[shift+orig[i],shift+left[i],i==leg?full:0];
                    if(i==leg)path=v;
                    else{if(v==null||v.Count!=1||v.First().Value!=1)throw new Exception("empty leg");basePoly+=v.First().Key-origin;}
                }
                if(path!=null)foreach(var e in path)if(!Closes(basePoly+e.Key-origin))bad+=e.Value;
            }
        }
        return bad;
    }
    static long[] JointCount(long[][] A,int g,bool fp,long original){
        var right=FoldPath(FoldPath(StartEnd(A,g,fp,false),0,g,fp,false),1,g,fp,false);
        var left=FoldPath(StartEnd(A,g,fp,true),2,g,fp,true);
        long total=0,bad=0;
        for(int ix=0;ix<3*g*g;ix++)for(int m=0;m<N;m++){
            var a=right[ix,m];var b=left[ix,full^m];if(a==null||b==null)continue;
            foreach(var u in a)foreach(var v in b){
                long n0=u.Value*v.Value;total+=n0;if(!Closes(u.Key+v.Key-origin))bad+=n0;
            }
        }
        if(total!=original)throw new Exception("uncut count "+total+" != "+original);
        long single=OneLongLoss(A,g,fp);if(single>bad)throw new Exception("single leg loss");return new[]{bad,single};
    }
    static long[] JointCuts(long[][] C,long[][] G,long[][][] P,long[][][] F,long p,long f){
        allPaths=new Dictionary<long,long>[5,5,N];PathHulls(0,3,P);PathHulls(3,5,F);
        var a=JointCount(C,3,false,p);var b=JointCount(G,2,true,f);
        return new[]{a[0],b[0],a[1],b[1]};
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
        if(k!=1||hp!=0||hm!=0)throw new Exception("one unmarked normal required");Setup(weights);var P=Paths(0,3);var F=Paths(3,5);var C=new long[27][];var G=new long[12][];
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
        long unp=p,unf=f;long[] cut=JointCuts(C,G,P,F,p,f);long bare=P[1][1][full]+contacts[1][1][full];p=p+3*tr+2*cy+rev+3*both-18*bare;f=f+fg-bare;
        if(p%12!=0||f%2!=0||bare%2!=0||p<0||f<0)throw new Exception("Burnside "+p+" "+f+" "+bare);
        return new[]{p/12,f/2,bare/2,unp,unf,cut[0],cut[1],cut[2],cut[3],p/12-(cut[0]-cut[2]+11)/12,f/2-(cut[1]-cut[3]+1)/2,bare/2};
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
            var r=Calculate(weights);Console.WriteLine(t[0]+" "+string.Join(" ",r));Console.Out.Flush();
        }
    }
}





