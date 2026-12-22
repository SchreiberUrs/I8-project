using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using M=B21Mixed.Mat;

internal static class B21PairFlux
{
    static M[][] Flat=new[]{new M[128],new M[128]};
    static M[] Sigma=new M[128];static int[,,] Reverse=new int[330,11,11];
    static int Bits(int v){int n=0;while(v!=0){v&=v-1;n++;}return n;}
    static void Setup(){
        var idx=new Dictionary<int,int>();var masks=new List<int>();
        for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int c=b+1;c<11;c++)for(int d=c+1;d<11;d++){
            int m=(1<<a)|(1<<b)|(1<<c)|(1<<d);idx[m]=masks.Count;masks.Add(m);
        }
        for(int g=0;g<330;g++)for(int j=0;j<11;j++)if((masks[g]&(1<<j))!=0){
            int rem=masks[g]^(1<<j);
            for(int i=0;i<11;i++)if((rem&(1<<i))==0){
                int sg=(Bits(rem%(1<<j))+Bits(rem%(1<<i)))%2==0?1:-1;
                Reverse[g,j,i]=sg*(1+idx[rem|(1<<i)]);
            }
        }
    }
    static void Contract(M op,M w,BigInteger scale,BigInteger[] raw){
        if(op.Count==0||w.Count==0)return;
        var v=new BigInteger[352];foreach(var z in w.Rows[0])v[z.Col]=z.Value;
        for(int f=0;f<330;f++){
            BigInteger sum=0;foreach(var e in op.Rows[f])if(!v[e.Col].IsZero)sum+=e.Value*v[e.Col];
            raw[f]+=scale*sum;
        }
    }
    static M Basis(int m,M[][] dt){
        BigInteger den=1;foreach(int s in B21Mixed.Subs[m])for(int j=0;j<2;j++){
            var v=dt[1-j][m^s];var op=Flat[j][s];if(v.Count!=0&&op.Count!=0)den=B21Mixed.Lcm(den,v.Den*op.Den);
        }
        var raw=new BigInteger[330];
        foreach(int s in B21Mixed.Subs[m])for(int j=0;j<2;j++){
            var v=dt[1-j][m^s];var op=Flat[j][s];if(v.Count==0||op.Count==0)continue;
            Contract(op,v,(j==0?-1:1)*den/(v.Den*op.Den),raw);
        }
        return B21Mixed.Pack(raw,4*den,1,330);
    }
    static M Source(int m,M[] x,M[] b){
        BigInteger den=1;
        foreach(int s in B21Mixed.Subs[m]){
            var o=B21Mixed.Form[s];var v=b[m^s];if(o.Count>0&&v.Count>0)den=B21Mixed.Lcm(den,o.Den*v.Den);
            var u=x[s];var sg=Sigma[m^s];if(u.Count>0&&sg.Count>0)den=B21Mixed.Lcm(den,u.Den*sg.Den);
        }
        var raw=new BigInteger[330];
        foreach(int s in B21Mixed.Subs[m]){
            var o=B21Mixed.Form[s];var v=b[m^s];
            if(o.Count>0&&v.Count>0){
                var vv=new BigInteger[330];foreach(var e in v.Rows[0])vv[e.Col]=e.Value;
                var scale=den/(o.Den*v.Den);
                for(int f=0;f<330;f++){
                    BigInteger w=0;foreach(var e in o.Rows[f])if(!vv[e.Col].IsZero)w+=e.Value*vv[e.Col];
                    raw[f]+=scale*w;
                }
            }
            var u=x[s];var sg=Sigma[m^s];if(u.Count==0||sg.Count==0)continue;
            var sc=den/(u.Den*sg.Den);BigInteger tr=0;
            for(int j=0;j<11;j++)foreach(var e in u.Rows[j])if(j==e.Col)tr+=e.Value;
            foreach(var z in sg.Rows[0]){
                var g=sc*z.Value;raw[z.Col]-=g*tr;
                for(int j=0;j<11;j++)foreach(var e in u.Rows[j]){
                    int c=Reverse[z.Col,j,e.Col];if(c!=0)raw[Math.Abs(c)-1]+=(c>0?g:-g)*e.Value;
                }
            }
        }
        return B21Mixed.Pack(raw,den,1,330);
    }
    static int Main(string[] a){
        try{
            B21Mixed.Load(a[0]);Setup();
            for(int m=0;m<128;m++)for(int j=0;j<2;j++)Flat[j][m]=B21Mixed.Flat(B21Mixed.Wave[j][m]);
            using(var r=B21Mixed.Zipped(a[2]))for(int m=0;m<128;m++){
                B21Mixed.ReadMat(r,11);Sigma[m]=B21Mixed.ReadMat(r,1);B21Mixed.ReadMat(r,11);B21Mixed.ReadMat(r,1);
            }
            using(var r=B21Mixed.Zipped(a[1]))using(var f=File.Create(a[3]))using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest))){
                for(int h=0;h<66;h++){
                    B21Mixed.Control();var x=new M[128];var dt=new[]{new M[128],new M[128]};var basis=new M[128];
                    for(int m=0;m<128;m++)x[m]=B21Mixed.ReadMat(r,11);
                    for(int j=0;j<2;j++)for(int m=0;m<128;m++)dt[j][m]=B21Mixed.ReadMat(r,1);
                    for(int m=0;m<128;m++)basis[m]=Basis(m,dt);
                    for(int m=0;m<128;m++)B21Mixed.WriteMat(w,Source(m,x,basis));
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}

