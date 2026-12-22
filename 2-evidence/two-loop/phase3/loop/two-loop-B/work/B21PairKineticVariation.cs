using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using E=B21Mixed.Entry;
using M=B21Mixed.Mat;

// First variations of all eleven principal RS matrices on a fixed coordinate W0.
internal static class B21PairKineticVariation
{
    const int N=352,H=66;
    static M[,] K=new M[32,11];static M[] L=new M[32];
    static M[,] C=new M[32,11];
    static void Main(string[] a){
        B21MetricSpin.Load(a[0],a[1]);
        int n=0;for(int x=0;x<11;x++)for(int y=x+1;y<11;y++)for(int z=y+1;z<11;z++)B21Spin.Axes[n++]=new[]{x,y,z};
        using(var r=B21Mixed.Zipped(a[2]))for(int m=0;m<32;m++){
            B21Mixed.ReadMat(r,N);var tri=B21Mixed.ReadMat(r,165*32);
            for(int j=0;j<11;j++){var e=new int[11];e[j]=1;K[m,j]=B21Mixed.Pack(B21Spin.Kinetic(tri,e),tri.Den,N,N);}
        }
        using(var r=B21Mixed.Zipped(a[3]))for(int m=0;m<32;m++){
            L[m]=B21Mixed.ReadMat(r,11);B21Mixed.ReadMat(r,1);B21Mixed.ReadMat(r,11);B21Mixed.ReadMat(r,1);
        }
        using(var f=File.Create(a[4]))using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest))){
            for(int m=0;m<32;m++){
                B21Mixed.Control();var l=L[m];
                for(int j=0;j<11;j++){
                    BigInteger d=l.Den;var raw=new BigInteger[N*121];
                    foreach(int s in B21Mixed.Subs[m])d=B21MetricSpin.Den(d,K[s,j],B21MetricSpin.W[0,m^s],1);
                    var ld=d/l.Den;
                    foreach(var e in l.Rows[j]){
                        int i=e.Col/32,b=e.Col%32;var v=ld*e.Value;
                        for(int h=0;h<11;h++){
                            raw[(32*h+b)*121+11*i+h]+=v;
                            raw[121*e.Col+12*h]-=v;
                        }
                    }
                    for(int t=0;t<11;t++)foreach(var e in l.Rows[t])raw[121*e.Col+11*t+j]+=ld*e.Value;
                    foreach(int s in B21Mixed.Subs[m]){
                        var k=K[s,j];var wave=B21MetricSpin.W[0,m^s];if(k.Count==0||wave.Count==0)continue;
                        var a0=new BigInteger[N];foreach(var e in wave.Rows[0])a0[e.Col]=e.Value;
                        var sc=d/(k.Den*wave.Den);
                        for(int i=0;i<N;i++)foreach(var v in k.Rows[i]){
                            var z=sc*v.Value;
                            for(int t=0;t<11;t++){
                                var x=a0[32*t+v.Col%32];if(!x.IsZero)raw[121*i+11*(v.Col/32)+t]+=z*x;
                            }
                        }
                    }
                    C[m,j]=B21Mixed.Pack(raw,d,N,121);
                    d=1;foreach(int s in B21Mixed.Subs[m])d=B21MetricSpin.Den(d,C[s,j],B21MetricSpin.X[m^s],1);
                    raw=new BigInteger[N*H];
                    foreach(int s in B21Mixed.Subs[m]){
                        var z=C[s,j];var x=B21MetricSpin.X[m^s];if(z.Count==0||x.Count==0)continue;var sc=d/(z.Den*x.Den);
                        for(int i=0;i<N;i++)foreach(var e in z.Rows[i]){
                            var v=sc*e.Value;foreach(var h in x.Rows[e.Col])raw[H*i+h.Col]+=v*h.Value;
                        }
                    }
                    B21Mixed.WriteMat(w,B21Mixed.Pack(raw,d,N,H));
                }
            }
        }
    }
}
