using System;
using System.IO;
using System.Collections.Generic;
using System.Linq;

public class B9OneMass {
    const int P=1009,m=8;
    static List<int[]> perms=new List<int[]>();
    static void All(int[] a,int k,int mask){
        if(k==m){perms.Add((int[])a.Clone());return;}
        for(int i=0;i<m;i++)if((mask&(1<<i))==0){a[k]=i;All(a,k+1,mask|(1<<i));}
    }
    static int[] Read(BinaryReader r,int n){var x=new int[n];for(int i=0;i<n;i++)x[i]=r.ReadInt32();return x;}
    static int Key(int[] p,int[] s){int k=0;foreach(int i in s)k=m*k+p[i];return k;}
    static int Mod(long x){return (int)((x%P+P)%P);}
    public static void Main(string[] args){
        int[][] graphs=File.ReadLines(args[1]).Select(x=>x.Split(' ').Select(int.Parse).ToArray()).ToArray();
        All(new int[m],0,0);int N=perms.Count;
        using(var r=new BinaryReader(File.OpenRead(args[0])))
        using(var o=new BinaryWriter(File.Create(args[2]))){
            int nf=r.ReadInt32(),w=r.ReadInt32(),ne=r.ReadInt32();
            int[][] es=new int[ne][];for(int j=0;j<ne;j++)es[j]=Read(r,4);
            int[][] id=new int[ne][];for(int j=0;j<ne;j++)id[j]=perms.Select(p=>Key(p,es[j])).ToArray();
            int[] ii=perms.Select(p=>Key(p,new int[]{0,1,2,3,4})).ToArray();
            byte[][] dot=new byte[64][];
            for(int i=0;i<m;i++)for(int j=0;j<m;j++){int a=i,b=j;dot[8*a+b]=perms.Select(p=>(byte)(8*p[a]+p[b])).ToArray();}
            o.Write(nf);o.Write(graphs.Length);o.Write(w);
            for(int fr=0;fr<nf;fr++){
                int[] ds=Read(r,4096),fs=Read(r,32768),X=Read(r,64*w);
                short[][] d=id.Select(qq=>qq.Select(k=>(short)ds[k]).ToArray()).ToArray();
                short[] five=ii.Select(k=>(short)fs[k]).ToArray();long[] bins=new long[64];
                foreach(int[] g in graphs){
                    Array.Clear(bins,0,bins.Length);var a=d[g[0]];var b=d[g[1]];var c=d[g[2]];var e=d[g[3]];
                    var edge=dot[8*g[4]+g[5]];
                    for(int q=0;q<N;q++)bins[edge[q]]+=(long)five[q]*a[q]*b[q]*c[q]*e[q];
                    for(int j=0;j<w;j++){long val=0;for(int i=0;i<64;i++)val+=(bins[i]%P)*X[w*i+j];o.Write((UInt16)Mod(val));}
                }
            }
        }
    }
}
