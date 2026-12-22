using System;
using System.IO;
using System.Numerics;
using Block=B21ThreeForm.Block;
using M=B21Mixed.Mat;

internal static class B21CentralHH
{
    const int Dim=78,N=165;
    static int[] Map=new int[Dim*Dim*Dim];static B21Moment Moments;
    static Block[] HC=new Block[128],Pair=new Block[32];static int[][] Mom=new int[128][];
    static BigInteger Run(StreamWriter w,int m,int u,int v){
        var A=HC[u];var B=Pair[m];var C=HC[v];var d=81*A.Den*B.Den*C.Den;
        int n=0;long cycles=0;BigInteger total=0;
        if(A.Count>0&&B.Count>0&&C.Count>0){
            var q=new int[11];for(int i=0;i<11;i++)q[i]=-Mom[v][i];
            var weights=Moments.At(Mom[u],q)[0];var sums=new BigInteger[weights.Length];var D=B21Coupled.D;var S=B21Coupled.S;
            B21ThreeForm.Contract(A,B,C,D[0],S[0],D[0],S[0],D[1],S[1],Map,Dim,sums,ref cycles);
            for(int i=0;i<weights.Length;i++)if(!sums[i].IsZero){
                if(w!=null&&(m==0||m==3||m==19||m==31)&&u==(32|(31^m))&&n<2)
                    w.WriteLine("q {0} {1} {2} {3} {4}",m,u,Moments.Codes[0][i],sums[i],d);
                n++;total+=weights[i]*sums[i];
            }
        }
        if(w!=null)w.WriteLine("s {0} {1} {2} {3} {4} {5}",m,u,n,cycles,total,d*Moments.Den);
        return total;
    }
    static void Main(string[] a){
        B21Mixed.Load(a[0]);B21Coupled.Metrics();
        using(var fr=B21Mixed.Zipped(a[1]))for(int m=0;m<128;m++){
            B21Mixed.ReadMat(fr,N);var hc=new M[11];
            for(int j=0;j<11;j++)hc[j]=B21Coupled.Extend(B21Mixed.ReadMat(fr,N),0,1,true,-1);
            for(int j=0;j<77;j++)B21Mixed.ReadMat(fr,N);if((m&96)==32||(m&96)==64)HC[m]=B21ThreeForm.Build(hc);
        }
        using(var hh=B21Mixed.Zipped(a[2]))for(int m=0;m<32;m++){
            B21Mixed.Control();var mat=new M[78];for(int j=0;j<78;j++)mat[j==0?77:j-1]=B21Coupled.Extend(B21Mixed.ReadMat(hh,66),0,0,false,1);
            Pair[m]=B21ThreeForm.Build(mat);
        }
        Moments=new B21Moment(a[3]);for(int i=0;i<Map.Length;i++)Map[i]=-1;for(int i=0;i<Moments.Codes[0].Length;i++)Map[Moments.Codes[0][i]]=i;
        var lines=File.ReadAllLines(a[4]);for(int m=0;m<128;m++)Mom[m]=Array.ConvertAll(lines[m].Split(' '),int.Parse);
        using(var w=new StreamWriter(a[5]))for(int m=0;m<32;m++){
            B21Mixed.Control();int rem=31^m;for(int s=rem;;s=(s-1)&rem){
                int u=32+s,v=64+(rem^s);var x=Run(w,m,u,v);var y=Run(null,m,v,u);
                if(x!=y)throw new Exception("central HH complete reverse "+m+" "+u);
                if(s==0)break;
            }
        }
    }
}
