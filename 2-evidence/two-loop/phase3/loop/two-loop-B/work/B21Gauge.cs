using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;
using M=B21Mixed.Mat;

internal static class B21Gauge
{
    static int[][] Ax=new int[165][];
    static int[][] Mom=new int[128][];
    static M[] H=new M[128],T=new M[128],G=new M[128];
    static void Read(string[] a){
        int n=0;for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)Ax[n++]=new[]{i,j,k};
        B21Mixed.Load(a[0]);
        // The stored momenta are p7 + P_m in upper coordinates.
        for(int m=0;m<128;m++){Mom[m]=new int[11];for(int i=0;i<11;i++)Mom[m][i]=B21Mixed.Momentum[m][i]-B21Mixed.Momentum[0][i];}
        using(var r=B21Mixed.Zipped(a[1]))for(int m=0;m<128;m++){H[m]=B21Mixed.ReadMat(r,352);T[m]=B21Mixed.ReadMat(r,165*32);}
        using(var r=B21Mixed.Zipped(a[2]))for(int m=0;m<128;m++){
            G[m]=B21Mixed.ReadMat(r,352);B21Mixed.ReadMat(r,32);for(int i=0;i<12;i++)B21Mixed.ReadMat(r,11);
        }
    }
    static void Check(int[] k,int id){
        var b=new BigInteger[352*32];
        for(int i=0;i<11;i++)for(int z=0;z<32;z++)b[(i*32+z)*32+z]=k[i];
        G[0]=B21Mixed.Pack(b,1,352,32);
        for(int m=0;m<128;m++){
            if(m%8==0)B21Mixed.Control();
            var res=new BigInteger[352*32];BigInteger d=1;
            foreach(int t in B21Mixed.Subs[m])if(G[t].Count!=0){
                if(H[m^t].Count!=0)d=B21Mixed.Lcm(d,G[t].Den*H[m^t].Den);
                if(T[m^t].Count!=0)d=B21Mixed.Lcm(d,G[t].Den*T[m^t].Den);
            }
            foreach(int t in B21Mixed.Subs[m]){
                var g=G[t];if(g.Count==0)continue;
                var h=H[m^t];var tri=T[m^t];var ca=d/(h.Den*g.Den);var cb=d/(tri.Den*g.Den);
                for(int i=0;i<352;i++)foreach(var x in h.Rows[i]){
                    var s=x.Value*ca;foreach(var y in g.Rows[x.Col])res[i*32+y.Col]+=s*y.Value;
                }
                for(int n=0;n<165;n++)for(int p=0;p<3;p++){
                    int i,j,q,sg;B21Spin.Coordinates(Ax[n],p,out i,out j,out q,out sg);
                    var s=sg*(k[q]+Mom[t][q])*cb;if(s.IsZero)continue;
                    for(int z=0;z<32;z++)foreach(var x in tri.Rows[32*n+z]){
                        var v=x.Value*s;
                        foreach(var y in g.Rows[32*j+x.Col])res[(32*i+z)*32+y.Col]+=v*y.Value;
                        foreach(var y in g.Rows[32*i+x.Col])res[(32*j+z)*32+y.Col]-=v*y.Value;
                    }
                }
            }
            for(int j=0;j<res.Length;j++)if(!res[j].IsZero)throw new Exception("local SUSY Noether residual "+id+" mask "+m+" entry "+j+" = "+res[j]+"/"+d);
        }
        Console.WriteLine("all 128 untruncated local generators passed at route "+id);
    }
    static int Main(string[] a){
        try{Read(a);Check(new[]{2,-1,1,3,2,1,2,1,-1,3,1},0);Check(new[]{1,2,-2,1,3,-1,2,3,-2,1,2},1);return 0;}
        catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
