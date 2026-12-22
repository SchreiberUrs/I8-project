using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using E=B21Mixed.Entry;
using M=B21Mixed.Mat;

internal static class B21MetricSpin
{
    internal const int N=352;
    internal static int[] Dual={5,6,7,8,9,0,1,2,3,4,10};
    internal static int[][] Mom=new int[128][],External=new int[2][];
    internal static M[] B=new M[128],X=new M[128],T=new M[128],Rho=new M[128],Flux=new M[128],Metric=new M[128],Res=new M[2];
    internal static M[,] C=new M[128,11],GB=new M[128,11],W=new M[2,128],DW=new M[2,128],GW=new M[2,128];
    static M[] H0=new M[128];static M[,] Dir=new M[128,11];static M[][] Mixed;
    internal static int[,] HI=new int[11,11],IJ=new int[11,11];internal static int[][] Blade=new int[55][],Axes=new int[66][];
    internal static void Load(string input,string site){
        B21Mixed.Load(input);int n=0;
        for(int i=0;i<11;i++)for(int j=i;j<11;j++){Axes[n]=new[]{i,j};HI[i,j]=HI[j,i]=n++;}
        n=0;for(int i=0;i<11;i++)for(int j=i+1;j<11;j++){Blade[n]=new[]{i,j};IJ[i,j]=IJ[j,i]=n++;}
        using(var r=B21Mixed.Zipped(site)){
            for(int m=0;m<128;m++){
                Mom[m]=new int[11];for(int i=0;i<11;i++)Mom[m][i]=r.ReadInt32();
                Metric[m]=B21Mixed.ReadMat(r,1);B[m]=B21Mixed.ReadMat(r,11);
                for(int mu=0;mu<11;mu++){C[m,mu]=B21Mixed.ReadMat(r,11);GB[m,mu]=B21Mixed.ReadMat(r,11);}
                X[m]=B21Mixed.ReadMat(r,121);T[m]=B21Mixed.ReadMat(r,55);Rho[m]=B21Mixed.ReadMat(r,330);Flux[m]=B21Mixed.ReadMat(r,1);
                for(int l=0;l<2;l++){W[l,m]=B21Mixed.ReadMat(r,1);DW[l,m]=B21Mixed.ReadMat(r,N);GW[l,m]=B21Mixed.ReadMat(r,N);}
            }
            for(int l=0;l<2;l++){External[l]=new int[11];for(int i=0;i<11;i++)External[l][i]=r.ReadInt32();}
            for(int l=0;l<2;l++)Res[l]=B21Mixed.ReadMat(r,1);
            if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();
        }
    }
    static void Symbols(string h,string mx){
        Mixed=B21Mixed.Open(mx);int n=0;
        for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)B21Spin.Axes[n++]=new[]{i,j,k};
        using(var r=B21Mixed.Zipped(h)){
            for(int m=0;m<128;m++){
                if(m%8==0)B21Mixed.Control();H0[m]=B21Mixed.ReadMat(r,N);var tri=B21Mixed.ReadMat(r,165*32);
                for(int j=0;j<11;j++){var e=new int[11];e[j]=1;Dir[m,j]=B21Mixed.Pack(B21Spin.Kinetic(tri,e),tri.Den,N,N);}
            }
        }
    }
    internal static BigInteger Den(BigInteger d,M a,M b,int ratio){
        return a.Count==0||b.Count==0?d:B21Mixed.Lcm(d,ratio*a.Den*b.Den);
    }
    static void ApplyE(M h,E[][] wave,BigInteger scale,BigInteger[] y){
        if(scale.IsZero||h.Count==0)return;
        for(int i=0;i<N;i++)foreach(var z in h.Rows[i]){
            var a=wave[z.Col%32];if(a.Length==0)continue;var v=z.Value*scale;
            foreach(var w in a)y[121*i+11*(z.Col/32)+w.Col]+=v*w.Value;
        }
    }
    static void Local(int leg,int m,BinaryWriter w){
        var res=Res[leg];BigInteger d=m==127?res.Den:BigInteger.One;
        var y=new BigInteger[N*121];var spin=new BigInteger[11][];var hp=new BigInteger[N];for(int i=0;i<11;i++)spin[i]=new BigInteger[N*55];
        foreach(int s in B21Mixed.Subs[m]){
            int t=m^s;var wave=W[leg,t];var mm=Mixed[leg][s];
            d=Den(d,H0[s],wave,1);d=Den(d,mm,Rho[t],4);d=Den(d,mm,Flux[t],4);
            for(int j=0;j<11;j++){d=Den(d,Dir[s,j],wave,1);d=Den(d,Dir[s,j],DW[leg,t],1);d=Den(d,Dir[s,j],GW[leg,t],2);}
        }
        if(m==127){
            var sc=d/res.Den;
            foreach(var z in res.Rows[0]){
                var val=z.Value*sc;for(int i=0;i<11;i++){
                    y[(32*i+z.Col%32)*121+11*(z.Col/32)+i]+=val;y[z.Col*121+12*i]-=val;
                }
            }
        }
        foreach(int s in B21Mixed.Subs[m]){
            int t=m^s;var wave=W[leg,t];var mm=Mixed[leg][s];var rh=Rho[t];var ff=Flux[t];
            var ws=new E[32][];var by=new List<E>[32];for(int i=0;i<32;i++)by[i]=new List<E>();
            foreach(var z in wave.Rows[0])by[z.Col%32].Add(new E(z.Col/32,z.Value));for(int i=0;i<32;i++)ws[i]=by[i].ToArray();
            if(wave.Count>0&&H0[s].Count>0)ApplyE(H0[s],ws,d/(H0[s].Den*wave.Den),y);
            for(int j=0;j<11;j++){
                var k=Dir[s,j];if(k.Count==0)continue;
                if(wave.Count!=0)ApplyE(k,ws,(External[leg][j]+Mom[t][Dual[j]])*(d/(k.Den*wave.Den)),y);
                var grad=DW[leg,t];var gam=GW[leg,t];var gg=spin[Dual[j]];
                var sd=grad.Count==0?0:d/(k.Den*grad.Den);var sg=gam.Count==0?0:d/(2*k.Den*gam.Den);
                for(int i=0;i<N;i++)foreach(var z in k.Rows[i]){
                    var v=grad.Rows[z.Col];if(v.Length>0){var a=sd*z.Value;foreach(var e in v)y[i*121+11*j+e.Col]+=a*e.Value;}
                    var b=gam.Rows[z.Col];if(b.Length>0){var a=sg*z.Value;foreach(var e in b)gg[i*55+e.Col]+=a*e.Value;}
                }
            }
            if(mm.Count>0&&rh.Count>0){
                var sc=d/(4*mm.Den*rh.Den);
                for(int f=0;f<330;f++)if(rh.Rows[f].Length>0)foreach(var a in mm.Rows[f]){
                    var z=sc*a.Value;foreach(var b in rh.Rows[f])y[121*a.Col+b.Col]+=z*b.Value;
                }
            }
            if(mm.Count>0&&ff.Count>0){
                var sc=d/(4*mm.Den*ff.Den);foreach(var b in ff.Rows[0])foreach(var a in mm.Rows[b.Col])hp[a.Col]+=sc*a.Value*b.Value;
            }
        }
        B21Mixed.WriteMat(w,B21Mixed.Pack(y,d,N,121));for(int mu=0;mu<11;mu++)B21Mixed.WriteMat(w,B21Mixed.Pack(spin[mu],d,N,55));
        B21Mixed.WriteMat(w,B21Mixed.Pack(hp,d,1,N));
    }
    static int Main(string[] a){
        try{
            Load(a[0],a[1]);Symbols(a[2],a[3]);
            using(var f=File.Create(a[4]))using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest))){
                for(int m=0;m<128;m++){
                    B21Mixed.Control();for(int l=0;l<2;l++)Local(l,m,w);
                    if(m%16==15)Console.WriteLine("open metric-spin local differential through mask "+m);
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}

