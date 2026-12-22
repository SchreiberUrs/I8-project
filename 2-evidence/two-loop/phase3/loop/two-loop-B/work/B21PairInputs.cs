using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using M=B21Mixed.Mat;

internal static class B21PairInputs
{
    static int[][] Ax=new int[165][];
    static int Main(string[] a){
        try{
            B21Mixed.Load(a[0]);var mixed=B21Mixed.Open(a[1]);var tri=new M[128];
            using(var r=B21Mixed.Zipped(a[2]))for(int m=0;m<128;m++){B21Mixed.ReadMat(r,352);tri[m]=B21Mixed.ReadMat(r,165*32);}
            var waves=new M[2,128];
            using(var r=B21Mixed.Zipped(a[3]))for(int j=0;j<2;j++)for(int m=0;m<128;m++)waves[j,m]=B21Mixed.ReadMat(r,1);
            int n=0;for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)Ax[n++]=new[]{i,j,k};
            using(var f=File.Create(a[4]))using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest))){
                for(int m=0;m<128;m++){
                    if(m%4==0)B21Mixed.Control();
                    foreach(int side in new[]{0,1}){
                        BigInteger den=1,df=1;
                        foreach(int s in B21Mixed.Subs[m]){
                            if(waves[side,m^s].Count>0&&tri[s].Count>0)den=B21Mixed.Lcm(den,tri[s].Den*waves[side,m^s].Den);
                            if(waves[1-side,m^s].Count>0&&mixed[side][s].Count>0)df=B21Mixed.Lcm(df,mixed[side][s].Den*waves[1-side,m^s].Den);
                        }
                        var L=new BigInteger[11*352];var flux=new BigInteger[330];
                        foreach(int s in B21Mixed.Subs[m]){
                            var t=tri[s];var wave=waves[side,m^s];var other=waves[1-side,m^s];var sm=mixed[side][s];
                            if(t.Count>0&&wave.Count>0){
                                var v=new BigInteger[352];foreach(var e in wave.Rows[0])v[e.Col]=e.Value;
                                var scale=den/(t.Den*wave.Den);
                                for(int z=0;z<165;z++)for(int p=0;p<3;p++){
                                    int i,j,k,sg;B21Spin.Coordinates(Ax[z],p,out i,out j,out k,out sg);
                                    var g=sg*scale;
                                    for(int d=0;d<32;d++){
                                        BigInteger x=0,y=0;
                                        foreach(var q in t.Rows[z*32+d]){x+=q.Value*v[j*32+q.Col];y+=q.Value*v[i*32+q.Col];}
                                        L[352*k+32*i+d]+=g*x;L[352*k+32*j+d]-=g*y;
                                    }
                                }
                            }
                            if(sm.Count>0&&other.Count>0){
                                var o=new BigInteger[352];foreach(var e in other.Rows[0])o[e.Col]=e.Value;
                                var sf=df/(sm.Den*other.Den);
                                for(int i=0;i<330;i++){BigInteger q=0;foreach(var e in sm.Rows[i])if(!o[e.Col].IsZero)q+=e.Value*o[e.Col];flux[i]-=sf*q;}
                            }
                        }
                        B21Mixed.WriteMat(w,B21Mixed.Pack(L,den,11,352));B21Mixed.WriteMat(w,B21Mixed.Pack(flux,4*df,1,330));
                    }
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
