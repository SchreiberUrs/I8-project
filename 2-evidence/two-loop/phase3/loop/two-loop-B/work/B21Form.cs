using System;
using System.IO;
using System.IO.Compression;
using System.Collections.Generic;
using System.Numerics;
using M=B21Mixed.Mat;

internal static class B21Form
{
    static int[] Dual={5,6,7,8,9,0,1,2,3,4,10};
    static readonly int[,] HS=new int[11,11];
    static int[][] Blade=new int[330][],Minor=new int[330][];
    static int[] Opp=new int[330],Sign=new int[330];
    internal static void Setup(){
        int n=0;for(int i=0;i<11;i++)for(int j=i;j<11;j++){HS[i,j]=HS[j,i]=n++;}
        var c3=new Dictionary<int,int>();var c4=new Dictionary<int,int>();n=0;
        for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)c3[(1<<i)|(1<<j)|(1<<k)]=n++;
        n=0;for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)for(int z=k+1;z<11;z++){
            int bits=(1<<i)|(1<<j)|(1<<k)|(1<<z);c4[bits]=n;Blade[n]=new[]{i,j,k,z};
            Minor[n]=new int[4];for(int a=0;a<4;a++)Minor[n][a]=c3[bits^(1<<Blade[n][a])];n++;
        }
        for(int i=0;i<330;i++){
            var a=Blade[i];int s=1,bits=0;
            for(int j=0;j<4;j++){bits|=1<<Dual[a[j]];for(int k=0;k<j;k++)if(Dual[a[k]]>Dual[a[j]])s=-s;}
            Opp[i]=c4[bits];Sign[i]=s;
        }
    }
    static BigInteger[][] Buffers(int n,int size){var a=new BigInteger[n][];for(int j=0;j<n;j++)a[j]=new BigInteger[size];return a;}
    internal static void Mixed(M flux,int[] p,BinaryWriter w,List<int> info){
        var buf=Buffers(12,165*66);
        for(int h=0;h<66;h++)foreach(var q in flux.Rows[h]){
            for(int i=0;i<4;i++){
                int a=Blade[q.Col][i],idx=Minor[q.Col][i]*66+h;var z=i%2==0?q.Value:-q.Value;
                buf[a+1][idx]+=z;buf[0][idx]+=p[a]*z;
            }
        }
        for(int j=0;j<12;j++){var a=B21Mixed.Pack(buf[j],flux.Den,165,66);info.Add(a.Count);B21Mixed.WriteMat(w,a);}
    }
    internal static void CC(M dens,M[] cs,int[] p,BinaryWriter w,List<int> counts){
        var quad=Buffers(66,165*165);var lin=Buffers(11,165*165);BigInteger d=dens.Den;
        foreach(var m in cs)if(m.Count>0)d=B21Mixed.Lcm(d,m.Den);
        var sc=d/dens.Den;
        for(int f=0;f<330;f++)foreach(var q in dens.Rows[f]){
            int F=Opp[f],G=Opp[q.Col];var pos=Sign[f]*Sign[q.Col]*q.Value;
            for(int i=0;i<4;i++)for(int j=0;j<4;j++){
                int a=Blade[F][i],b=Blade[G][j],idx=165*Minor[F][i]+Minor[G][j];
                var z=(i+j)%2==0?pos:-pos;quad[HS[a,b]][idx]+=z;
                if(p[a]!=0)lin[b][idx]+=p[a]*sc*z;
            }
        }
        for(int a=0;a<11;a++){
            var m=cs[Dual[a]];var factor=d/m.Den;
            for(int i=0;i<165;i++)foreach(var z in m.Rows[i])lin[a][165*i+z.Col]+=factor*z.Value;
            var A=B21Mixed.Pack(lin[a],d,165,165);counts.Add(A.Count);B21Mixed.WriteMat(w,A);
        }
        for(int a=0;a<66;a++){var q=B21Mixed.Pack(quad[a],dens.Den,165,165);counts.Add(q.Count);B21Mixed.WriteMat(w,q);}
    }
    static int Main(string[] a){
        try{
            B21Mixed.Load(a[0]);Setup();
            using(var r=B21Mixed.Zipped(a[1]))using(var q=B21Mixed.Zipped(a[2]))
            using(var f=File.Create(a[3]))using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest)))
            using(var log=new StreamWriter(a[4])){
                for(int m=0;m<128;m++)B21Mixed.ReadMat(q,165);
                for(int m=0;m<128;m++)B21Mixed.ReadMat(q,11);
                for(int m=0;m<128;m++)B21Mixed.ReadMat(q,66);
                for(int m=0;m<128;m++){
                    if(m%8==0)B21Mixed.Control();
                    var dens=B21Mixed.ReadMat(r,330);var cs=new M[11];
                    for(int j=0;j<11;j++)cs[j]=B21Mixed.ReadMat(r,165);
                    var flux=B21Mixed.ReadMat(q,66);var p=new int[11];
                    for(int i=0;i<11;i++)p[i]=B21Mixed.Momentum[m][Dual[i]]-B21Mixed.Momentum[0][Dual[i]];
                    var info=new List<int>();Mixed(flux,p,w,info);CC(dens,cs,p,w,info);
                    log.WriteLine(m+" "+string.Join(" ",info));
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
