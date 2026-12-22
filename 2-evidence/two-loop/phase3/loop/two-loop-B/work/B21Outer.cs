using System;
using System.IO;
using System.IO.Compression;
using System.Collections.Generic;
using System.Numerics;
using System.Diagnostics;
using E=B21Mixed.Entry;
using P=B21Mixed.Pair;
using M=B21Mixed.Mat;

internal static class B21Outer
{
    const int N=330, L=11;
    struct Term {
        internal int Index;
        internal BigInteger Value;
        internal Term(int index, BigInteger val){Index=index;Value=val;}
    }
    sealed class Rule{
        internal int Mode,Key;
        internal Term[] Terms;
    }
    sealed class Atlas{
        internal List<Rule>[] Rules=new List<Rule>[11];
        internal List<int>[][] Needed=new List<int>[11][];
        internal BigInteger[] Den;
        internal int Coefficients;
    }
    sealed class Weights{
        internal BigInteger Den;
        internal Dictionary<int,BigInteger> Data=new Dictionary<int,BigInteger>();
    }
    static P[][][] Basis=new P[66][][];
    static int[][] Keys;

    static void Universal(string name,string keyFile){
        using(var rd=B21Mixed.Zipped(name)){
            var grid=new List<P>[66,330];
            for(int i=0;i<330;i++){
                int h=rd.ReadInt32();
                for(int j=0;j<h;j++){
                    int col=rd.ReadInt32(),key=rd.ReadInt32(),val=rd.ReadInt32();
                    if(grid[key,i]==null)grid[key,i]=new List<P>();grid[key,i].Add(new P(col,val));
                }
            }
            for(int a=0;a<66;a++){
                Basis[a]=new P[330][];
                for(int i=0;i<330;i++)Basis[a][i]=grid[a,i]==null?new P[0]:grid[a,i].ToArray();
            }
        }
        var raw=File.ReadAllLines(keyFile);Keys=new int[2][];
        for(int s=0;s<2;s++)Keys[s]=Array.ConvertAll(raw[s].Split(' '),int.Parse);
    }
    static Term[] Maxwell(int q,M D){
        int a=q/66,b=q%66;var outp=new Dictionary<int,BigInteger>();
        for(int l=0;l<N;l++)if(Basis[a][l].Length!=0){
            foreach(var d in D.Rows[l])foreach(var i in Basis[a][l])foreach(var j in Basis[b][d.Col]){
                int k=i.Col*N+j.Col;BigInteger old;outp.TryGetValue(k,out old);
                outp[k]=old+(i.Value*j.Value)*d.Value;
            }
        }
        var z=new List<Term>();foreach(var t in outp)if(!t.Value.IsZero)z.Add(new Term(t.Key,t.Value));
        return z.ToArray();
    }
    static Term[] ChernSimons(int q,M[] C,BigInteger den){
        int c=q%11,b=(q/11)%11,a=q/121;var z=new List<Term>();var mat=C[c];
        if(mat.Count==0)return z.ToArray();
        var sc=den/mat.Den;
        for(int i=0;i<165;i++)foreach(var h in mat.Rows[i])
            foreach(var x in B21Mixed.Wedge[a][i])foreach(var y in B21Mixed.Wedge[b][h.Col])
                z.Add(new Term(N*x.Col+y.Col,sc*h.Value*(x.Value*y.Value)));
        return z.ToArray();
    }
    static Atlas Geometry(M D,M[] C){
        var graph=new Atlas();var mask=new bool[11][];
        for(int l=0;l<11;l++){graph.Rules[l]=new List<Rule>();mask[l]=new bool[N*N];}
        BigInteger den=1;foreach(var r in C)if(r.Count>0)den=B21Mixed.Lcm(den,r.Den);
        graph.Den=new[]{D.Den,den};
        for(int s=0;s<2;s++){
            var groups=new Dictionary<int,Term[]>();
            foreach(int code in Keys[s]){
                int q=code/11,l=code%11;
                Term[] ts;
                if(!groups.TryGetValue(q,out ts)){
                    ts=s==0?Maxwell(q,D):ChernSimons(q,C,den);groups.Add(q,ts);
                    graph.Coefficients+=ts.Length;
                }
                if(ts.Length>0){
                    graph.Rules[l].Add(new Rule{Mode=s,Key=code,Terms=ts});
                    foreach(var item in ts){
                        int i=item.Index/N,j=item.Index%N;
                        mask[l][item.Index]=true;mask[l][j*N+i]=true;
                    }
                }
            }
        }
        for(int l=0;l<11;l++){
            graph.Needed[l]=new List<int>[N];
            for(int i=0;i<N;i++){
                var v=new List<int>();
                for(int j=0;j<N;j++)if(mask[l][i*N+j])v.Add(j);
                graph.Needed[l][i]=v;
            }
        }
        return graph;
    }
    static Weights Weight(BinaryReader r,bool keep){
        var a=new Weights();a.Den=B21Mixed.ReadInt(r);int n=r.ReadInt32();
        for(int i=0;i<n;i++){int key=r.ReadInt32();var val=B21Mixed.ReadInt(r);if(keep)a.Data.Add(key,val);}
        return a;
    }
    static void SpinAt(int l,M A,M B,List<int>[] needed,BigInteger[] target){
        var val=new BigInteger[352];
        for(int i=0;i<N;i++){
            if(needed[i].Count==0)continue;
            Array.Clear(val,0,352);
            foreach(var a in A.Rows[i])foreach(var r in B21Mixed.Spin[l][a.Col])val[r.Col]+=a.Value*r.Value;
            foreach(int j in needed[i]){
                BigInteger c=0;
                if(A.Rows[i].Length!=0)foreach(var b in B.Rows[j])if(!val[b.Col].IsZero)c+=val[b.Col]*b.Value;
                target[N*i+j]=c;
            }
        }
    }
    static void Evaluate(StreamWriter w,int v,int m,Atlas atlas,M A,M B,Weights[,] weight){
        var result=new BigInteger[2,2];var e=new BigInteger[N*N];
        int active=0;
        if(A.Count!=0&&B.Count!=0){
            for(int l=0;l<L;l++){
                if(atlas.Rules[l].Count==0)continue;
                SpinAt(l,A,B,atlas.Needed[l],e);
                foreach(var rule in atlas.Rules[l]){
                    int s=rule.Mode;BigInteger f,g;
                    bool p=weight[0,s].Data.TryGetValue(rule.Key,out f),q=weight[1,s].Data.TryGetValue(rule.Key,out g);
                    if(!p&&!q)continue;
                    BigInteger a=0,b=0;
                    foreach(var h in rule.Terms){
                        int i=h.Index/N,j=h.Index%N;
                        if(p&&!e[h.Index].IsZero)a+=h.Value*e[h.Index];
                        if(q&&!e[N*j+i].IsZero)b+=h.Value*e[N*j+i];
                    }
                    if(p)result[0,s]+=a*f;if(q)result[1,s]+=b*g;
                    if(!a.IsZero||!b.IsZero)active++;
                }
            }
        }
        for(int j=0;j<2;j++)for(int s=0;s<2;s++){
            var den=A.Den*B.Den*atlas.Den[s]*weight[j,s].Den;
            var d=BigInteger.GreatestCommonDivisor(result[j,s],den);
            w.WriteLine("{0} {1} {2} {3} {4} {5} {6}",v,m,j,s,result[j,s]/d,den/d,active);
        }
    }
    static int Main(string[] args){
        try{
            B21Mixed.Load(args[0]);var matrices=B21Mixed.Open(args[1]);Universal(args[2],args[3]);
            var selected=new HashSet<int>(Array.ConvertAll(args[7].Split(','),int.Parse));
            using(var geometry=B21Mixed.Zipped(args[4]))using(var weights=B21Mixed.Zipped(args[5])){
                for(int v=0;v<128;v++){
                    M D=B21Mixed.ReadMat(geometry,N);var C=new M[11];
                    for(int j=0;j<11;j++)C[j]=B21Mixed.ReadMat(geometry,165);
                    if(v==0)continue;
                    bool want=selected.Contains(v);
                    B21Mixed.Control();var clock=Stopwatch.StartNew();
                    var atlas=want?Geometry(D,C):null;
                    string outFile=Path.Combine(args[6],"v"+v.ToString("D3")+".txt");
                    using(var w=want?new StreamWriter(outFile):null){
                        for(int m=0;m<128;m++)if((v&m)==0){
                            var wt=new Weights[2,2];
                            for(int j=0;j<2;j++)for(int s=0;s<2;s++)wt[j,s]=Weight(weights,want);
                            if(want){
                                B21Mixed.Control();
                                Evaluate(w,v,m,atlas,matrices[0][m],matrices[1][127^v^m],wt);
                            }
                        }
                    }
                    if(want)Console.WriteLine("pure boson mask {0} retained map entries {1}, {2:F2}s",v,atlas.Coefficients,clock.Elapsed.TotalSeconds);
                }
                if(geometry.BaseStream.ReadByte()!=-1||weights.BaseStream.ReadByte()!=-1)throw new InvalidDataException("extra data");
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
