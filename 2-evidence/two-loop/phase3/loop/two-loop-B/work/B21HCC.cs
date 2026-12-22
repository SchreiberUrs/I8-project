using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using System.Linq;
using System.Diagnostics;
using M=B21Mixed.Mat;
using E=B21Mixed.Entry;

internal static class B21HCC {
    const int N=330;
    static int[] du={5,6,7,8,9,0,1,2,3,4,10};
    static int[][] H=new int[66][];static int[] HD=new int[67],blade=new int[N],index=new int[2048],dualblade=new int[N];
    static int[,,] change=new int[N,11,11];
    static M[] U=new M[128],P=new M[128],D=new M[128],J=new M[128];static int[][] subs=new int[128][];
    static BigInteger[][] W=new BigInteger[128][];static BigInteger[] WD=new BigInteger[128];
    static int[,] wi=new int[66,66];static int[] iz,jz;static int[] sampleH={0,20,48,66},sampleM={0,1,31,96};
    struct Map {internal int col,z,sg;}
    static Map[][] map=new Map[N][];
    static int Bit(int x){int k=0;while(x!=0){x&=x-1;k++;}return k;}
    static void Init(string dir){
        int h=0;
        for(int i=0;i<11;i++)for(int j=i;j<11;j++)H[h++]=new[]{i,j};
        for(h=0;h<66;h++){var a=H[h];HD[h]=Array.FindIndex(H,b=>b[0]==Math.Min(du[a[0]],du[a[1]])&&b[1]==Math.Max(du[a[0]],du[a[1]]));}
        HD[66]=66;int n=0;
        for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int c=b+1;c<11;c++)for(int d=c+1;d<11;d++){
            int bits=(1<<a)|(1<<b)|(1<<c)|(1<<d);index[bits]=n;blade[n++]=bits;
        }
        for(int f=0;f<N;f++)for(int j=0;j<11;j++)if((blade[f]&(1<<j))!=0){
            int r=blade[f]^(1<<j);
            for(int i=0;i<11;i++)if((r&(1<<i))==0){
                int sg=(Bit(r% (1<<j))+Bit(r% (1<<i)))%2==0?1:-1;change[f,j,i]=sg*(1+index[r|(1<<i)]);
            }
        }
        for(int m=0;m<128;m++){var a=new List<int>();for(int s=m;;s=(s-1)&m){a.Add(s);if(s==0)break;}subs[m]=a.ToArray();}
        using(var r=B21Mixed.Zipped(Path.Combine(dir,"B21-HCC-inputs.bin.gz"))){
            for(int m=0;m<128;m++){U[m]=B21Mixed.ReadMat(r,11);P[m]=B21Mixed.ReadMat(r,11);}
            int k=r.ReadInt32();iz=new int[k];jz=new int[k];for(int t=0;t<k;t++){iz[t]=r.ReadInt32();jz[t]=r.ReadInt32();wi[iz[t],jz[t]]=t+1;}
            for(int m=0;m<128;m++){WD[m]=B21Mixed.ReadInt(r);W[m]=new BigInteger[k];for(int t=0;t<k;t++)W[m][t]=B21Mixed.ReadInt(r);}
            if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException("input");
        }
        using(var r=B21Mixed.Zipped(Path.Combine(dir,"B21-coordinate-maps.bin.gz")))for(int i=0;i<N;i++){
            var row=new Map[r.ReadInt32()];for(int j=0;j<row.Length;j++)row[j]=new Map{col=r.ReadInt32(),z=r.ReadInt32(),sg=r.ReadInt32()};map[i]=row;
        }
        foreach(bool pair in new[]{false,true})using(var r=B21Mixed.Zipped(Path.Combine(dir,pair?"B21-pair-form-inputs.bin.gz":"B21-outer-geometry.bin.gz"))){
            for(int m=0;m<128;m++){
                (pair?J:D)[m]=B21Mixed.ReadMat(r,N);
                for(int i=0;i<11;i++)B21Mixed.ReadMat(r,165);
                if(pair){B21Mixed.ReadMat(r,66);for(int i=0;i<11;i++)r.ReadInt32();}
            }
            if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException("form density");
        }
    }
    // Store the transpose of the action of 2 R(U h) on upper-reference four-form rows.
    static M R(M u,int h){
        var result=new M(N);result.Den=2*u.Den;
        var A=new BigInteger[11,11];
        for(int i=0;i<11;i++)foreach(var z in u.Rows[du[i]]){
            if(h==66){A[i,z.Col]+=z.Value;continue;}
            var a=H[h];
            if(z.Col==a[0])A[i,du[a[1]]]+=z.Value;
            if(a[0]!=a[1]&&z.Col==a[1])A[i,du[a[0]]]+=z.Value;
        }
        BigInteger tr=0;for(int i=0;i<11;i++)tr+=A[i,i];
        var adj=new List<E>[11];for(int j=0;j<11;j++){adj[j]=new List<E>();for(int i=0;i<11;i++)if(i!=j&&!A[i,j].IsZero)adj[j].Add(new E(i,-2*A[i,j]));}
        for(int f=0;f<N;f++){
            var z=tr;var row=new List<E>();
            for(int j=0;j<11;j++)if((blade[f]&(1<<j))!=0){
                z-=2*A[j,j];
                foreach(var a in adj[j]){int target=change[f,j,a.Col];if(target!=0)row.Add(new E(Math.Abs(target)-1,target>0?a.Value:-a.Value));}
            }
            if(!z.IsZero)row.Add(new E(f,z));result.Count+=row.Count;result.Rows[f]=row.ToArray();
        }
        return result;
    }
    static M[] AllR(M[] u,int h){var r=new M[128];for(int m=0;m<128;m++)if(u[m].Count!=0)r[m]=R(u[m],h);return r;}
    static void Apply(M trans,M form,BigInteger den,BigInteger[] dst){
        if(trans==null||trans.Count==0||form.Count==0)return;var scale=den/(trans.Den*form.Den);
        for(int i=0;i<N;i++)if(form.Rows[i].Length!=0)foreach(var r in trans.Rows[i]){
            int off=N*r.Col;var z=r.Value*scale;
            foreach(var f in form.Rows[i])dst[off+f.Col]+=z*f.Value;
        }
    }
    static M Vertex(int m,M[] a,M[] b){
        var basis=b==null?D:J;BigInteger den=1;
        foreach(int s in subs[m]){
            if(a[s]!=null&&a[s].Count!=0&&basis[m^s].Count!=0)den=B21Mixed.Lcm(den,a[s].Den*basis[m^s].Den);
            if(b!=null&&b[s]!=null&&b[s].Count!=0&&D[m^s].Count!=0)den=B21Mixed.Lcm(den,b[s].Den*D[m^s].Den);
        }
        var raw=new BigInteger[N*N];foreach(int s in subs[m]){Apply(a[s],basis[m^s],den,raw);if(b!=null)Apply(b[s],D[m^s],den,raw);}
        for(int i=0;i<N;i++)for(int j=0;j<i;j++)if(raw[N*i+j]!=raw[N*j+i])throw new Exception("asymmetric Maxwell cubic "+m+" "+i+" "+j);
        return B21Mixed.Pack(raw,den,N,N);
    }
    static int LeftTest(int i){return (i*17+3)%11-5;}
    static int RightTest(int i){return (i*13+5)%17-8;}
    static BigInteger Probe(M v){
        BigInteger sum=0;for(int i=0;i<N;i++){int l=LeftTest(i);if(l==0)continue;
            foreach(var z in v.Rows[i]){int n=l*RightTest(z.Col);if(n!=0)sum+=n*z.Value;}}
        return sum;
    }
    static void Sew(StreamWriter l,int h,int m,M a,M b){
        var dense=new BigInteger[N][];for(int i=0;i<N;i++)if(b.Rows[i].Length>0){
            var row=new BigInteger[N];foreach(var z in b.Rows[i])row[z.Col]=z.Value;dense[i]=row;}
        var xs=new BigInteger[iz.Length];long cycles=0;
        if(a.Count!=0&&b.Count!=0&&Array.Exists(W[m],z=>!z.IsZero))for(int i=0;i<N;i++){
            if(a.Rows[i].Length==0)continue;
            foreach(var y in map[i]){
                var row=dense[y.col];if(row==null)continue;
                foreach(var v in a.Rows[i])foreach(var x in map[v.Col]){
                    int k=wi[x.z,y.z]-1;
                    if(k<0||W[m][k].IsZero||row[x.col].IsZero)continue;
                    var term=v.Value*row[x.col];int sg=x.sg*y.sg;
                    if(sg==1)xs[k]+=term;else if(sg== -1)xs[k]-=term;else xs[k]+=sg*term;
                    cycles++;
                }
            }
        }
        BigInteger sum=0;int nz=0,hold=0;for(int k=0;k<iz.Length;k++){
            int other=wi[jz[k],iz[k]]-1;if(other<0||W[m][k]!=W[m][other]||xs[k]!=xs[other])throw new Exception("two identical form lines");
            if(xs[k].IsZero)continue;nz++;sum+=xs[k]*W[m][k];
            if(hold<2&&sampleH.Contains(h)&&sampleM.Contains(m)){l.WriteLine("t "+m+" "+iz[k]+" "+jz[k]+" "+xs[k]+" "+(a.Den*b.Den));hold++;}
        }
        l.WriteLine("s "+m+" "+a.Count+" "+b.Count+" "+nz+" "+cycles+" "+sum+" "+(a.Den*b.Den*WD[m]));
    }
    static void Main(string[] args){
        Init(args[0]);var watch=Stopwatch.StartNew();
        foreach(int h in args[2].Split(',').Select(int.Parse)){
            B21Mixed.Control();var a=AllR(U,h);var b=AllR(P,h);var p=HD[h]==h?a:AllR(U,HD[h]);string stem=Path.Combine(args[1],"h"+h.ToString("D2"));
            using(var log=new StreamWriter(stem+".txt"))using(var file=File.Create(stem+".gz"))using(var hold=new BinaryWriter(new GZipStream(file,CompressionLevel.Fastest))){
                for(int m=0;m<128;m++)if(((m>>5)&1)==((m>>6)&1)){
                    if(m%8==0)B21Mixed.Control();
                    var left=Vertex(m,a,b);var right=Vertex(127^m,p,null);
                    log.WriteLine("v "+m+" "+Probe(left)+" "+left.Den+" "+Probe(right)+" "+right.Den);
                    if(sampleH.Contains(h)&&sampleM.Contains(m)){B21Mixed.WriteMat(hold,left);B21Mixed.WriteMat(hold,right);}
                    Sew(log,h,m,left,right);
                }
            }
            Console.WriteLine("direction "+h+" "+watch.Elapsed.TotalSeconds.ToString("F2"));
        }
    }
}

