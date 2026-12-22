using System;
using System.IO;
using System.Collections.Generic;
using System.Numerics;
using System.Diagnostics;
using E=B21Mixed.Entry;
using P=B21Mixed.Pair;
using M=B21Mixed.Mat;

internal static class B21Sew
{
    static int[] Axis(int a,int b,int x,int y){var v=new int[11];v[a]+=x;v[b]+=y;return v;}
    internal static P[][] Combine(int[] x,P[][][] input,int n,int cols){
        var result=new P[n][];var terms=new List<P>();var a=new int[cols];
        for(int i=0;i<n;i++){
            Array.Clear(a,0,a.Length);terms.Clear();
            for(int j=0;j<11;j++)if(x[j]!=0)foreach(var e in input[j][i])a[e.Col]+=x[j]*e.Value;
            for(int j=0;j<cols;j++)if(a[j]!=0)terms.Add(new P(j,a[j]));result[i]=terms.ToArray();
        }
        return result;
    }
    internal sealed class FormSpin{
        internal E[][] Rows=new E[165][];
        internal BigInteger[][] Dense=new BigInteger[165][];
    }
    internal static FormSpin Exterior(P[][] d,M a){
        var t=new FormSpin();var support=new List<E>();
        for(int i=0;i<165;i++){
            var row=new BigInteger[352];
            foreach(var j in d[i])foreach(var z in a.Rows[j.Col])row[z.Col]+=j.Value*z.Value;
            support.Clear();
            for(int j=0;j<352;j++)if(!row[j].IsZero)support.Add(new E(j,row[j]));
            t.Dense[i]=row;t.Rows[i]=support.ToArray();
        }
        return t;
    }
    internal static BigInteger Bracket(FormSpin left,P[][] rs,FormSpin right){
        BigInteger total=0;
        for(int i=0;i<165;i++){
            var dual=B21Mixed.Metric[i][0];var v=right.Dense[dual.Col];BigInteger row=0;
            foreach(var a in left.Rows[i]){
                BigInteger value=0;
                foreach(var b in rs[a.Col])if(!v[b.Col].IsZero)value+=b.Value*v[b.Col];
                row+=a.Value*value;
            }
            total+=dual.Value*row;
        }
        return total;
    }
    static bool Test(int m){return m==1||m==18||m==65||m==91||m==126;}
    internal static void Run(string input,string open,string txt){
        B21Mixed.Load(input);var all=B21Mixed.Open(open);var stop=Stopwatch.StartNew();
        var e=new[]{Axis(4,9,2,1),Axis(10,10,1,0),Axis(4,4,1,0),Axis(9,9,1,0)};
        var de=new P[4][][];var re=new P[4][][];
        for(int i=0;i<4;i++){de[i]=Combine(e[i],B21Mixed.Wedge,165,330);re[i]=Combine(e[i],B21Mixed.Spin,352,352);}
        using(var outp=new StreamWriter(txt)){
            for(int m=0;m<128;m++){
                if(m%4==0)B21Mixed.Control();
                var a=all[0][m];var b=all[1][127^m];var p=B21Mixed.Momentum[m];
                var dp=Combine(p,B21Mixed.Wedge,165,330);var rp=Combine(p,B21Mixed.Spin,352,352);
                var ap=Exterior(dp,a);var bp=Exterior(dp,b);var den=a.Den*b.Den;
                for(int j=0;j<(Test(m)?4:2);j++){
                    var ae=Exterior(de[j],a);var be=Exterior(de[j],b);
                    var s1=Bracket(ae,rp,be);
                    var left=Bracket(ae,re[j],bp);var right=Bracket(ap,re[j],be);
                    if(Test(m)){
                        if(s1!=Bracket(be,rp,ae)||left!=Bracket(bp,re[j],ae)||right!=Bracket(be,re[j],ap))
                            throw new Exception("reversal failed");
                    }
                    outp.WriteLine("{0} {1} {2} {3} {4} {5}",m,j,s1,left,right,den);
                }
            }
        }
        Console.WriteLine("all two-switch normal traces in {0:F2}s",stop.Elapsed.TotalSeconds);
    }
}
