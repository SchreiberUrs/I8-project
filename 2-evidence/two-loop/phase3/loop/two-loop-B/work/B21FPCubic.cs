using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using System.Diagnostics;
using M=B21Mixed.Mat;
using P=B21Mixed.Pair;

// Independent complex commuting FP loop, one real form propagator, and two dressed C-ghost-ghost ends.
internal static class B21FPCubic
{
    static M[] Q=new M[128],E=new M[128],X=new M[128],DeltaE=new M[128];
    static P[][][] Tmpl=new P[330][][];
    static P[][][] Gamma=new P[11][][],GammaT=new P[11][][];
    static int[][] Axes;
    static BigInteger[] Den=new BigInteger[128];
    static BigInteger[][] Weight=new BigInteger[128][];
    static int[,,] Change=new int[330,11,11];
    static int Bits(int v){int n=0;while(v!=0){v&=v-1;n++;}return n;}
    static void Prepare(string path){
        using(var r=B21Mixed.Zipped(path)){
            for(int m=0;m<128;m++){Q[m]=B21Mixed.ReadMat(r,330);E[m]=B21Mixed.ReadMat(r,11);X[m]=B21Mixed.ReadMat(r,11);DeltaE[m]=B21Mixed.ReadMat(r,11);}
            for(int f=0;f<330;f++){
                Tmpl[f]=new P[121][];
                for(int a=0;a<121;a++){
                    var v=new P[r.ReadInt32()];for(int i=0;i<v.Length;i++)v[i]=new P(r.ReadInt32(),r.ReadInt32());Tmpl[f][a]=v;
                }
            }
            for(int a=0;a<11;a++){
                Gamma[a]=B21Mixed.ReadSmall(r);GammaT[a]=new P[32][];
                for(int i=0;i<32;i++){
                    var w=new List<P>();
                    for(int j=0;j<32;j++)foreach(var z in Gamma[a][j])if(z.Col==i)w.Add(new P(j,z.Value));
                    GammaT[a][i]=w.ToArray();
                    if(w.Count>1||Gamma[a][i].Length>1)throw new InvalidDataException("nonmonomial Witt Clifford generator");
                }
            }
            Axes=new int[r.ReadInt32()][];
            for(int a=0;a<Axes.Length;a++){Axes[a]=new int[4];for(int i=0;i<4;i++)Axes[a][i]=r.ReadInt32();}
            for(int m=0;m<128;m++){Den[m]=B21Mixed.ReadInt(r);Weight[m]=new BigInteger[Axes.Length];for(int a=0;a<Axes.Length;a++)Weight[m][a]=B21Mixed.ReadInt(r);}
            if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();
        }
        var idx=new Dictionary<int,int>();var masks=new List<int>();
        for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int c=b+1;c<11;c++)for(int d=c+1;d<11;d++){
            int m=(1<<a)|(1<<b)|(1<<c)|(1<<d);idx[m]=masks.Count;masks.Add(m);
        }
        for(int z=0;z<330;z++)for(int col=0;col<11;col++){
            int f=masks[z];if((f&(1<<col))==0)continue;
            int rem=f^(1<<col);
            for(int row=0;row<11;row++)if((rem&(1<<row))==0){
                int sg=(Bits(rem%(1<<col))+Bits(rem%(1<<row)))%2==0?1:-1;
                Change[z,col,row]=sg*(1+idx[rem|(1<<row)]);
            }
        }
    }
    static M Wedge(M v){
        var a=new BigInteger[330*330];
        for(int f=0;f<330;f++)for(int j=0;j<11;j++)foreach(var z in v.Rows[j]){
            int code=Change[f,z.Col,j];if(code!=0)a[330*f+Math.Abs(code)-1]+=code>0?z.Value:-z.Value;
        }
        return B21Mixed.Pack(a,v.Den,330,330);
    }
    static M Tangent(M frame){
        var a=new BigInteger[330*1024];
        for(int i=0;i<11;i++)foreach(var z in frame.Rows[i])for(int f=0;f<330;f++){
            foreach(var t in Tmpl[f][11*i+z.Col])a[1024*f+t.Col]+=z.Value*t.Value;
        }
        return B21Mixed.Pack(a,frame.Den,330,1024);
    }
    static void Add(M left,M right,BigInteger den,BigInteger[] output){
        if(left.Count==0||right.Count==0)return;
        var scale=den/(left.Den*right.Den);
        for(int i=0;i<330;i++)foreach(var l in left.Rows[i]){
            var z=scale*l.Value;foreach(var u in right.Rows[l.Col])output[1024*i+u.Col]+=z*u.Value;
        }
    }
    static M Product(int m,M[] left,M[] right,M[] other,M[] second){
        BigInteger den=1;
        foreach(int s in B21Mixed.Subs[m]){
            if(left[s].Count>0&&right[m^s].Count>0)den=B21Mixed.Lcm(den,left[s].Den*right[m^s].Den);
            if(other!=null&&other[s].Count>0&&second[m^s].Count>0)den=B21Mixed.Lcm(den,other[s].Den*second[m^s].Den);
        }
        var a=new BigInteger[330*1024];
        foreach(int s in B21Mixed.Subs[m]){
            Add(left[s],right[m^s],den,a);
            if(other!=null)Add(other[s],second[m^s],den,a);
        }
        return B21Mixed.Pack(a,den,330,1024);
    }
    static BigInteger Trace(M left,BigInteger[][] right,int i,int j,int a,int b){
        BigInteger sum=0;
        for(int c=0;c<165;c++){
            var di=B21Mixed.Wedge[i][c];if(di.Length==0)continue;
            var g=B21Mixed.Metric[c][0];var dj=B21Mixed.Wedge[j][g.Col];if(dj.Length==0)continue;
            if(di.Length!=1||dj.Length!=1)throw new InvalidDataException("form exterior monomial");
            var y=right[dj[0].Col];if(y==null)continue;
            BigInteger sub=0;
            foreach(var z in left.Rows[di[0].Col]){
                var sa=Gamma[a][z.Col%32];var br=GammaT[b][z.Col/32];if(sa.Length==0||br.Length==0)continue;
                var yy=y[32*sa[0].Col+br[0].Col];if(!yy.IsZero)sub+=z.Value*yy*(sa[0].Value*br[0].Value);
            }
            sum+=g.Value*di[0].Value*dj[0].Value*sub;
        }
        return sum;
    }
    static void Sample(StreamWriter w,int side,int m,M v){
        if(m!=0&&m!=1&&m!=5&&m!=32&&m!=67&&m!=95&&m!=126&&m!=127)return;
        int n=0;
        for(int f=0;f<330&&n<3;f++)if(v.Rows[f].Length>0){
            var z=v.Rows[f][v.Rows[f].Length/2];w.WriteLine("q {0} {1} {2} {3} {4} {5}",side,m,f,z.Col,z.Value,v.Den);n++;
        }
    }
    static void Sew(StreamWriter w,int m,M left,M right){
        var dense=new BigInteger[330][];
        for(int f=0;f<330;f++)if(right.Rows[f].Length>0){
            var r=new BigInteger[1024];foreach(var z in right.Rows[f])r[z.Col]=z.Value;dense[f]=r;
        }
        BigInteger sum=0;int nz=0;
        if(left.Count!=0&&right.Count!=0)for(int ix=0;ix<Axes.Length;ix++){
            var weight=Weight[m][ix];if(weight.IsZero)continue;
            var ax=Axes[ix];var v=Trace(left,dense,ax[0],ax[1],ax[2],ax[3]);
            if(!v.IsZero){
                if(nz==0&&(m==0||m==3||m==32||m==79))w.WriteLine("t {0} {1} {2} {3}",m,ix,v,left.Den*right.Den);
                nz++;sum+=weight*v;
            }
        }
        w.WriteLine("s {0} {1} {2} {3}",m,nz,sum,Den[m]*left.Den*right.Den);
    }
    static int Main(string[] a){
        try{
            B21Mixed.Load(a[0]);Prepare(a[1]);var timer=Stopwatch.StartNew();
            var flat=new M[128];var delta=new M[128];var wedge=new M[128];var pure=new M[128];
            for(int m=0;m<128;m++){if(m%4==0)B21Mixed.Control();flat[m]=Tangent(E[m]);delta[m]=Tangent(DeltaE[m]);wedge[m]=Wedge(X[m]);}
            for(int m=0;m<128;m++){if(m%4==0)B21Mixed.Control();pure[m]=Product(m,Q,flat,null,null);}
            using(var f=File.Create(a[3]))using(var open=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest)))
            using(var log=new StreamWriter(a[2])){
                for(int m=0;m<128;m++){
                    B21Mixed.Control();var paired=Product(m,Q,delta,wedge,pure);
                    B21Mixed.WriteMat(open,pure[m]);B21Mixed.WriteMat(open,paired);
                    log.WriteLine("d {0} {1} {2}",m,pure[m].Count,paired.Count);
                    Sample(log,0,m,pure[m]);Sample(log,1,m,paired);Sew(log,m,paired,pure[127^m]);
                    if(m%16==15)Console.WriteLine("directed FP mask {0} elapsed {1:F2}s",m,timer.Elapsed.TotalSeconds);
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}

