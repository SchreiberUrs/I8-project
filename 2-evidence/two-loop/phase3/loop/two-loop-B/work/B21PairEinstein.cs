using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using M=B21Mixed.Mat;

internal static class B21PairEinstein
{
    static readonly int[] Ref={2,-1,1,3,2,1,2,1,-1,3,1};
    static M Sum(M a,M b){
        var d=B21Mixed.Lcm(a.Den,b.Den);var raw=new BigInteger[66*66];
        for(int i=0;i<66;i++){
            foreach(var q in a.Rows[i])raw[66*i+q.Col]+=q.Value*(d/a.Den);
            foreach(var q in b.Rows[i])raw[66*i+q.Col]+=q.Value*(d/b.Den);
        }
        return B21Mixed.Pack(raw,d,66,66);
    }
    static void Main(string[] a){
        B21Mixed.Load(a[0]);B21Boson.Initialize();var p=new M[64][];var g=new B21Boson.Conn[64];
        var rK=new M[32];var moment=new int[32][];
        using(var rd=B21Mixed.Zipped(a[1])){
            for(int m=0;m<64;m++)p[m]=B21Boson.Principal(B21Mixed.ReadMat(rd,165));
            for(int m=0;m<64;m++)g[m]=B21Boson.Build(B21Mixed.ReadMat(rd,11));
            for(int m=0;m<32;m++){rK[m]=B21Mixed.ReadMat(rd,66);moment[m]=new int[11];for(int i=0;i<11;i++)moment[m][i]=rd.ReadInt32();}
        }
        using(var spin=B21Mixed.Zipped(a[2]))using(var file=File.Create(a[3]))
        using(var w=new BinaryWriter(new GZipStream(file,CompressionLevel.Fastest)))using(var log=new StreamWriter(a[4])){
            for(int m=0;m<32;m++){
                B21Mixed.Control();var l=B21Boson.Slopes(32+m,p,g);var high=p[32+m];
                var zero=B21Boson.Evaluate(rK[m],l,high,Ref,-1);
                zero=Sum(zero,B21Mixed.ReadMat(spin,66));for(int j=0;j<11;j++)l[j]=Sum(l[j],B21Mixed.ReadMat(spin,66));
                int lc=0,hc=0;B21Mixed.WriteMat(w,zero);foreach(var v in l){B21Mixed.WriteMat(w,v);lc+=v.Count;}
                foreach(var v in high){B21Boson.Reverse(v,v,m);B21Mixed.WriteMat(w,v);hc+=v.Count;}
                for(int j=0;j<12;j++){
                    var k=new int[11];if(j<11)k[j]=1;var rev=new int[11];for(int i=0;i<11;i++)rev[i]=-k[i]-moment[m][i];
                    B21Boson.Reverse(B21Boson.Evaluate(zero,l,high,k,1),B21Boson.Evaluate(zero,l,high,rev,1),m);
                }
                log.WriteLine(m+" "+zero.Count+" "+lc+" "+hc);
            }
        }
    }
}
