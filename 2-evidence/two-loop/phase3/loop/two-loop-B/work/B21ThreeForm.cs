using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;
using System.Diagnostics;
using M=B21Mixed.Mat;

internal static class B21ThreeForm
{
    const int N=165,Dim=77,Size=Dim*Dim*Dim;
    internal struct Term{internal int Axis;internal BigInteger Value;internal Term(int a,BigInteger v){Axis=a;Value=v;}}
    internal sealed class Group{internal int Row,Col;internal int AxisMask;internal Term[] Terms;}
    internal sealed class Block{
        internal BigInteger Den;internal List<Group>[] ByRow=new List<Group>[N],ByCol=new List<Group>[N];
        internal Group[] At=new Group[N*N];internal long Count;
    }
    static int[] Dual={5,6,7,8,9,0,1,2,3,4,10},FormDual=new int[N],FormSign=new int[N];
    static int[] KeyIndex=new int[Size];static int[][] Mom=new int[128][];static int[] Pair;
    static Block[] Pure=new Block[128],Paired=new Block[128];
    static B21Moment Moment;
    static Block Read(BinaryReader r){
        for(int j=0;j<12;j++)B21Mixed.ReadMat(r,N);
        var ds=new M[Dim];for(int j=0;j<Dim;j++)ds[j]=B21Mixed.ReadMat(r,N);return Build(ds);
    }
    internal static Block Build(M[] ds){
        var x=new Block();x.Den=1;
        foreach(var a in ds)if(a!=null&&a.Count!=0)x.Den=B21Mixed.Lcm(x.Den,a.Den);
        var grid=new Dictionary<int,List<Term>>();
        for(int j=0;j<ds.Length;j++){
            var a=ds[j];if(a==null)continue;var sc=x.Den/a.Den;
            for(int i=0;i<a.Rows.Length;i++)foreach(var e in a.Rows[i]){
                int key=N*i+e.Col;List<Term> l;
                if(!grid.TryGetValue(key,out l)){l=new List<Term>();grid[key]=l;}
                l.Add(new Term(j,sc*e.Value));x.Count++;
            }
        }
        for(int i=0;i<N;i++){x.ByRow[i]=new List<Group>();x.ByCol[i]=new List<Group>();}
        foreach(var u in grid){
            int i=u.Key/N,j=u.Key%N;var z=new Group{Row=i,Col=j,Terms=u.Value.ToArray()};
            x.ByRow[i].Add(z);x.ByCol[j].Add(z);x.At[u.Key]=z;
        }
        return x;
    }
    internal static void Contract(Block A,Block B,Block C,int[] da,int[] sa,int[] db,int[] sb,int[] dc,int[] sc,int[] index,int dim,BigInteger[] sums,ref long cycles){
            for(int i=0;i<da.Length;i++){
                foreach(var a in A.ByRow[i])foreach(var b in B.ByCol[da[i]]){
                    var c=C.At[N*db[b.Row]+dc[a.Col]];if(c==null)continue;
                    int sg=sa[i]*sb[b.Row]*sc[a.Col];cycles++;
                    foreach(var at in a.Terms)foreach(var bt in b.Terms){
                        int off=dim*(at.Axis*dim+bt.Axis);BigInteger z=0;bool made=false;
                        foreach(var ct in c.Terms){
                            int id=index[off+ct.Axis];if(id<0)continue;
                            if(!made){z=at.Value*bt.Value*sg;made=true;}
                            if(ct.Axis<11)sums[id]-=z*ct.Value;else sums[id]+=z*ct.Value;
                        }
                    }
                }
            }
    }
    static BigInteger Evaluate(StreamWriter w,int m,int u,int v,int role,Block A,Block B,Block C,int[] p,int[] P){
        var d=A.Den*B.Den*C.Den;BigInteger total=0;int nz=0;long cycles=0;
        if(A.Count!=0&&B.Count!=0&&C.Count!=0){
            var weight=Moment.At(p,P)[0];var sums=new BigInteger[weight.Length];
            Contract(A,B,C,FormDual,FormSign,FormDual,FormSign,FormDual,FormSign,KeyIndex,Dim,sums,ref cycles);
            bool keep=(m==0&&u==3)||(m==4&&u==32)||(m==32&&u==8)||(m==3&&u==12);
            for(int i=0;i<weight.Length;i++)if(!sums[i].IsZero){
                if(w!=null&&keep&&nz<2)w.WriteLine("q {0} {1} {2} {3} {4} {5}",m,u,role,Moment.Codes[0][i],sums[i],d);
                nz++;total+=sums[i]*weight[i];
            }
        }
        if(w!=null)w.WriteLine("s {0} {1} {2} {3} {4} {5} {6}",m,u,role,nz,cycles,total,d*Moment.Den);
        return total;
    }
    static int Main(string[] a){
        try{
            B21Mixed.Load(a[0]);using(var r=B21Mixed.Zipped(a[1]))using(var q=B21Mixed.Zipped(a[2])){
                for(int m=0;m<128;m++){Pure[m]=Read(r);Paired[m]=Read(q);}
            }
            for(int i=0;i<N;i++){FormDual[i]=B21Mixed.Metric[i][0].Col;FormSign[i]=B21Mixed.Metric[i][0].Value;}
            Moment=new B21Moment(a[3]);for(int i=0;i<Size;i++)KeyIndex[i]=-1;
            for(int i=0;i<Moment.Codes[0].Length;i++)KeyIndex[Moment.Codes[0][i]]=i;
            var ps=File.ReadAllLines(a[4]);for(int m=0;m<128;m++)Mom[m]=Array.ConvertAll(ps[m].Split(' '),int.Parse);
            Pair=Array.ConvertAll(ps[128].Split(' '),int.Parse);
            foreach(int m in Array.ConvertAll(a[6].Split(','),int.Parse)){
                B21Mixed.Control();var timer=Stopwatch.StartNew();int rest=127^m;
                using(var log=new StreamWriter(Path.Combine(a[5],"m"+m.ToString("D3")+".txt"))){
                    for(int u=(rest-1)&rest;u>0;u=(u-1)&rest){
                        B21Mixed.Control();int v=rest^u;if(v==0)continue;
                        var p=new int[11];var P=new int[11];for(int i=0;i<11;i++){p[i]=Pair[i]+Mom[m][i];P[i]=-Mom[v][i];}
                        var forward=Evaluate(log,m,u,v,0,Paired[m],Pure[u],Pure[v],p,P);
                        if((m==0&&u==3)||(m==4&&u==32)||(m==32&&u==8)||(m==3&&u==12)){
                            var rp=new int[11];var rt=new int[11];for(int i=0;i<11;i++){rp[i]=-P[i];rt[i]=-p[i];}
                            var reverse=Evaluate(null,m,u,v,0,Pure[v],Pure[u],Paired[m],rp,rt);
                            if(forward!=reverse)throw new Exception("integrated reverse route "+m+" "+u);
                            log.WriteLine("r {0} {1} {2} {3}",m,u,forward,Paired[m].Den*Pure[u].Den*Pure[v].Den*Moment.Den);
                        }
                        if(u<v){Evaluate(log,m,u,v,1,Pure[u],Paired[m],Pure[v],Mom[u],P);}
                    }
                }
                Console.WriteLine("three form paired mask {0} in {1:F2}s",m,timer.Elapsed.TotalSeconds);
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
