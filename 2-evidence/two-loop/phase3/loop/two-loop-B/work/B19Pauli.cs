using System;
using System.Collections.Generic;
using System.IO;
using System.IO.Compression;
using System.Diagnostics;

class B19Pauli {
    const int D=11, N=66, C=165, M=18;
    struct Entry { public int dst,x,y,poly; public Entry(int d,int a,int b,int p){dst=d;x=a;y=b;poly=p;} }
    struct Base { public int key,poly; public Base(int k,int p){key=k;poly=p;} }
    class KeyEquality : IEqualityComparer<long[]> {
        public bool Equals(long[] a,long[] b){for(int i=0;i<M;i++)if(a[i]!=b[i])return false;return true;}
        public int GetHashCode(long[] a){unchecked{int h=17;for(int i=0;i<M;i++)h=h*31+a[i].GetHashCode();return h;}}
    }
    class Poly {
        public long[] value; public int[] ix;
        public Poly(long[] v){value=v;var l=new List<int>();for(int i=0;i<M;i++)if(v[i]!=0)l.Add(i);ix=l.ToArray();}
    }
    static List<Poly> all=new List<Poly>();
    static Dictionary<long[],int> ids=new Dictionary<long[],int>(new KeyEquality());
    static Dictionary<long,int> mult=new Dictionary<long,int>();
    static int[,] product=new int[M,M],tri=new int[N,N];
    static int[] positional={161051,14641,1331,121,11,1,0};
    static Entry[,][] R=new Entry[12,3][];
    static int[][] triples=new int[C][];
    static long accepted=0;
    static int Id(long[] a){
        int id;if(ids.TryGetValue(a,out id))return id;
        id=all.Count;all.Add(new Poly(a));ids.Add(a,id);return id;
    }
    static int Blend(int a,int b){
        if(a==0||b==0)return 0;if(a==1)return b;if(b==1)return a;
        if(a>b){int t=a;a=b;b=t;}
        long key=((long)a<<32)|(uint)b;int ret;if(mult.TryGetValue(key,out ret))return ret;
        Poly u=all[a],v=all[b];var z=new long[M];
        checked {foreach(int i in u.ix)foreach(int j in v.ix){int k=product[i,j];if(k>=0)z[k]+=u.value[i]*v.value[j];}}
        ret=Id(z);mult.Add(key,ret);return ret;
    }
    static void Add(long[] dest,int offset,int poly,long scale){
        if(poly==0||scale==0)return;
        accepted++;Poly x=all[poly];checked {foreach(int k in x.ix)dest[offset+k]+=scale*x.value[k];}
    }
    static BinaryReader Reader(string path){return new BinaryReader(new GZipStream(File.OpenRead(path),CompressionMode.Decompress));}
    static void Setup(string path,bool density){
        for(int i=0;i<M;i++)for(int j=0;j<M;j++)product[i,j]=(i%3+j%3<3 && i/3%3+j/3%3<3 && i/9+j/9<2)?i+j:-1;
        int t=0;for(int i=0;i<N;i++)for(int j=i;j<N;j++)tri[j,i]=tri[i,j]=t++;
        t=0;for(int i=0;i<D;i++)for(int j=i+1;j<D;j++)for(int k=j+1;k<D;k++)triples[t++]=new int[]{i,j,k};
        using(var br=Reader(path)){
            int n=br.ReadInt32();for(int k=0;k<n;k++){long[] a=new long[M];for(int j=0;j<M;j++)a[j]=br.ReadInt64();if(Id(a)!=k)throw new Exception("duplicate input");}
            for(int s=0;s<12;s++)for(int d=0;d<3;d++){
                int len=br.ReadInt32();var x=new Entry[len];for(int j=0;j<len;j++)x[j]=new Entry(br.ReadInt32(),br.ReadInt32(),br.ReadInt32(),br.ReadInt32());
                if(s<11&&density)x=d==0?new Entry[]{new Entry(s,-1,-1,1)}:new Entry[0];
                R[s,d]=x;
            }
        }
    }
    static void Bases(int start,int r,int s,int[] src,int key,int poly,List<Base> dst){
        if(start==7){dst.Add(new Base(key,poly));return;}
        if(start==r||start==s){Bases(start+1,r,s,src,key,poly,dst);return;}
        foreach(Entry a in R[src[start],0]){int k=Blend(poly,a.poly);if(k!=0)Bases(start+1,r,s,src,key+a.dst*positional[start],k,dst);}
    }
    static void Tuple(long[] dest,int c,int[] src,long scale,int[] flat){
        var bs=new List<Base>();
        for(int r=0;r<7;r++)for(int s=r;s<7;s++){
            bs.Clear();Bases(0,r,s,src,0,1,bs);
            foreach(Base b in bs){
                if(r==s){
                    foreach(Entry h in R[src[r],2]){
                        int v=flat[b.key+h.dst*positional[r]];if(v==0)continue;
                        Add(dest,(C*tri[h.x,h.y]+c)*M,Blend(b.poly,h.poly),scale*v);
                    }
                } else {
                    foreach(Entry l in R[src[r],1]){
                        int k=b.key+l.dst*positional[r],p=Blend(b.poly,l.poly);
                        if(p==0)continue;
                        foreach(Entry h in R[src[s],1]){
                            int v=flat[k+h.dst*positional[s]];if(v==0)continue;
                            Add(dest,(C*tri[l.x,h.x]+c)*M,Blend(p,h.poly),scale*v*(l.x==h.x?2:1));
                        }
                    }
                }
            }
        }
    }
    static int[] Flat(BinaryReader br){
        var z=new int[121*330];for(int i=0;i<z.Length;i++)z[i]=br.ReadInt32();
        int[] ix=new int[2048];int n=0;
        for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int c=b+1;c<11;c++)for(int d=c+1;d<11;d++)ix[(1<<a)|(1<<b)|(1<<c)|(1<<d)]=n++;
        var f=new int[1771561];
        for(int i=0;i<14641;i++){
            int a=i/1331,b=i/121%11,c=i/11%11,d=i%11;
            if(a==b||a==c||a==d||b==c||b==d||c==d)continue;
            int neg=(a>b?1:0)+(a>c?1:0)+(a>d?1:0)+(b>c?1:0)+(b>d?1:0)+(c>d?1:0);
            int j=ix[(1<<a)|(1<<b)|(1<<c)|(1<<d)],sg=(neg%2==0?1:-1);
            for(int k=0;k<121;k++)f[k*14641+i]=sg*z[k*330+j];
        }
        return f;
    }
    static void Run(string table,string fi,string output,bool density){
        var watch=Stopwatch.StartNew();Setup(table,density);
        using(var inp=Reader(fi))using(var fs=File.Create(output))using(var gz=new GZipStream(fs,CompressionLevel.Fastest)){
            int[,] vec=new int[4,11];for(int i=0;i<4;i++)for(int j=0;j<D;j++)vec[i,j]=inp.ReadInt32();
            var buffer=new byte[1<<20];
            for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
                var dst=new long[2211*C*M];int[] f=Flat(inp);
                for(int a=0;a<D;a++)if(vec[i,a]!=0)for(int b=0;b<D;b++)if(vec[j,b]!=0){
                    long sc=(long)vec[i,a]*vec[j,b];for(int c=0;c<C;c++){
                        var I=triples[c];int[] src={a,b,4,I[0],I[1],I[2],11};
                        Tuple(dst,c,src,sc,f);
                    }
                }
                int size=dst.Length*8;
                for(int off=0;off<size;off+=buffer.Length){int n=Math.Min(buffer.Length,size-off);Buffer.BlockCopy(dst,off,buffer,0,n);gz.Write(buffer,0,n);}
                Console.WriteLine("pair "+i+","+j+" elapsed "+watch.Elapsed.TotalSeconds.ToString("F3"));
            }
        }
        Console.WriteLine("polynomials "+all.Count+" charged terms "+accepted+" wall "+watch.Elapsed.TotalSeconds.ToString("F3"));
    }
    static int Main(string[] args){try{Run(args[0],args[1],args[2],args.Length==4&&args[3]=="density");return 0;}catch(Exception e){Console.Error.WriteLine(e);return 1;}}
}

