using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;
using System.Diagnostics;
using E=B21Mixed.Entry;
using P=B21Mixed.Pair;
using M=B21Mixed.Mat;

internal static class B21Center
{
    const int S=352,N=330;
    struct IndexValue{internal int At,Id;internal IndexValue(int a,int d){At=a;Id=d;}}
    struct Form{internal int I,J,Val;internal Form(int i,int j,int v){I=i;J=j;Val=v;}}
    sealed class Rule{internal int Mode,Which,PointKey;internal IndexValue[] Data;}
    sealed class Atlas{
        internal List<Rule>[] Rows=new List<Rule>[66];
        internal bool[][] Needed=new bool[66][];
        internal List<BigInteger> Vals=new List<BigInteger>();
        internal Dictionary<BigInteger,int> Pool=new Dictionary<BigInteger,int>();
        internal BigInteger[] Den;internal long Size;
        internal int ValueId(BigInteger value){
            int id;if(Pool.TryGetValue(value,out id))return id;
            id=Vals.Count;Pool.Add(value,id);Vals.Add(value);return id;
        }
    }
    static List<Form>[] Forms=new List<Form>[66];
    static int[][] PairAxes=new int[66][];
    static B21Moment Moment;
    static M[][] Open;
    static int[] IRoute={2,-1,0,2,1,1,2,0,-1,0,0};
    static void Basis(string name){
        for(int a=0;a<66;a++)Forms[a]=new List<Form>();int idx=0;
        for(int i=0;i<11;i++)for(int j=i;j<11;j++)PairAxes[idx++]=new[]{i,j};
        using(var r=B21Mixed.Zipped(name)){
            for(int i=0;i<N;i++){int ct=r.ReadInt32();for(int j=0;j<ct;j++){
                int g=r.ReadInt32(),a=r.ReadInt32(),val=r.ReadInt32();Forms[a].Add(new Form(i,g,val));
            }}
        }
        int n=0;
        for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)B21Spin.Axes[n++]=new[]{i,j,k};
    }
    // Entries are indexed as incoming spin at the first Pauli switch and outgoing at the second.
    static IndexValue[] Sandwich(Atlas atlas,int left,M Ht,int right){
        var ls=new List<IndexValue>();
        if(Ht.Count==0)return ls.ToArray();
        var R=B21Mixed.Spin[left];var T=B21Mixed.Spin[right];
        for(int i=0;i<S;i++){
            var line=new BigInteger[S];
            foreach(var x in R[i])foreach(var h in Ht.Rows[x.Col]){
                var z=h.Value*x.Value;
                foreach(var y in T[h.Col])line[y.Col]+=z*y.Value;
            }
            for(int j=0;j<S;j++)if(!line[j].IsZero)ls.Add(new IndexValue(i*S+j,atlas.ValueId(line[j])));
        }
        return ls.ToArray();
    }
    static M Transpose(M a){
        var d=new List<E>[S];for(int i=0;i<S;i++)d[i]=new List<E>();
        for(int i=0;i<S;i++)foreach(var z in a.Rows[i])d[z.Col].Add(new E(i,z.Value));
        var b=new M(S);b.Den=a.Den;b.Count=a.Count;for(int i=0;i<S;i++)b.Rows[i]=d[i].ToArray();return b;
    }
    static Atlas Geometry(M constant,M tri){
        var atlas=new Atlas();atlas.Den=new[]{tri.Den,constant.Den};
        var H=new M[12];H[11]=Transpose(constant);
        for(int i=0;i<11;i++){
            var e=new int[11];e[i]=1;
            // All eleven principal matrices have the same denominator tri.Den; do not reduce per direction.
            H[i]=B21Mixed.Pack(B21Spin.Kinetic(tri,e),1,S,S);
        }
        for(int i=0;i<66;i++){atlas.Rows[i]=new List<Rule>();atlas.Needed[i]=new bool[S*S];}
        var cache=new Dictionary<int,IndexValue[]>();
        for(int s=0;s<2;s++)for(int idx=0;idx<Moment.Codes[s].Length;idx++){
            int key=Moment.Codes[s][idx];int q=key;int c=q%11;q/=11;
            int b=s==0?q%11:11;if(s==0)q/=11;int a=q%11;q/=11;
            int k=(a*12+b)*11+c;IndexValue[] term;
            if(!cache.TryGetValue(k,out term)){
                term=Sandwich(atlas,a,H[b],c);cache.Add(k,term);atlas.Size+=term.Length;
            }
            if(term.Length==0)continue;
            atlas.Rows[q].Add(new Rule{Mode=s,Which=idx,PointKey=key,Data=term});
            foreach(var x in term)atlas.Needed[q][x.At]=true;
        }
        return atlas;
    }
    static int ProductValue(int q,int s,int code,int[] r,int[] y){
        int c=code%11;code/=11;int m=s==0?r[code%11]:1;if(s==0)code/=11;
        int a=code%11;var v=PairAxes[q];return IRoute[v[0]]*IRoute[v[1]]*r[a]*m*y[c];
    }
    static void RunOne(StreamWriter w,int v,int m,Atlas a){
        var first=Open[0][m];var other=Open[1][127^m^v];var p=B21Mixed.Momentum[m];var P0=new int[11];
        for(int i=0;i<11;i++)P0[i]=p[i]+B21Mixed.Momentum[v][i]-B21Mixed.Momentum[0][i];
        var moment=Moment.At(p,P0);
        var total=new BigInteger[2];var hold=new BigInteger[2];int active=0;
        bool check=(v==127&&m==0)||(v==32&&m==7)||(v==97&&m==2)||(v==8&&m==3);
        if(first.Count>0&&other.Count>0){
            var raw=new BigInteger[S*S];var r=new int[11];var y=new int[11];
            for(int i=0;i<11;i++){r[i]=IRoute[i]+p[i];y[i]=IRoute[i]+P0[i];}
            for(int q=0;q<66;q++){
                if(a.Rows[q].Count==0)continue;Array.Clear(raw,0,raw.Length);var need=a.Needed[q];
                foreach(var f in Forms[q]){
                    foreach(var x in first.Rows[f.I]){
                        int off=S*x.Col;var z=f.Val==1?x.Value:f.Val==-1?-x.Value:f.Val*x.Value;
                        foreach(var b in other.Rows[f.J])if(need[off+b.Col])raw[off+b.Col]+=z*b.Value;
                    }
                }
                foreach(var rule in a.Rows[q]){
                    int s=rule.Mode;var mult=moment[s][rule.Which];int trial=check?ProductValue(q,s,rule.PointKey,r,y):0;
                    if(mult.IsZero&&trial==0)continue;
                    BigInteger val=0;
                    foreach(var b in rule.Data)if(!raw[b.At].IsZero)val+=raw[b.At]*a.Vals[b.Id];
                    if(!val.IsZero){total[s]+=val*mult;hold[s]+=val*trial;active++;}
                }
            }
        }
        for(int s=0;s<2;s++){
            var d=first.Den*other.Den*a.Den[s];var den=d*Moment.Den;
            var h=BigInteger.GreatestCommonDivisor(total[s],den);var g=BigInteger.GreatestCommonDivisor(hold[s],d);
            w.WriteLine("{0} {1} {2} {3} {4} {5} {6} {7} {8}",v,m,s,total[s]/h,den/h,active,check?1:0,hold[s]/g,d/g);
        }
    }
    static int Main(string[] a){
        try{
            B21Mixed.Load(a[0]);Open=B21Mixed.Open(a[1]);Basis(a[2]);Moment=new B21Moment(a[3]);
            var selected=new HashSet<int>(Array.ConvertAll(a[6].Split(','),int.Parse));
            using(var rd=B21Mixed.Zipped(a[4]))for(int v=0;v<128;v++){
                var z=B21Mixed.ReadMat(rd,352);var tri=B21Mixed.ReadMat(rd,165*32);
                if(!selected.Contains(v))continue;
                B21Mixed.Control();var watch=Stopwatch.StartNew();var atlas=Geometry(z,tri);
                using(var w=new StreamWriter(Path.Combine(a[5],"v"+v.ToString("D3")+".txt"))){
                    for(int m=0;m<128;m++)if((m&v)==0){B21Mixed.Control();RunOne(w,v,m,atlas);}
                }
                Console.WriteLine("middle boson mask {0} retained spin entries {1} pooled {2}, {3:F2}s",v,atlas.Size,atlas.Vals.Count,watch.Elapsed.TotalSeconds);
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
