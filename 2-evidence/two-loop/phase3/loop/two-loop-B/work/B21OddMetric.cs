using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;
using System.Diagnostics;
using M=B21Mixed.Mat;
using Term=B21ThreeForm.Term;
using Group=B21ThreeForm.Group;
using Block=B21ThreeForm.Block;
using Pair=B21Mixed.Pair;

internal static class B21OddMetric
{
    const int Sdim=352,N=165;
    static int[] Dual={5,6,7,8,9,0,1,2,3,4,10};static bool[] Eta=new bool[66];
    sealed class Switch{
        internal BigInteger Den;internal Group[] Cell;internal List<Group>[] ByCol;internal int Count;
        internal Switch(int nc){Cell=new Group[Sdim*nc];ByCol=new List<Group>[nc];for(int i=0;i<nc;i++)ByCol[i]=new List<Group>();}
        internal void Finish(Dictionary<int,List<Term>> grid){
            foreach(var e in grid){var l=new Group{Row=e.Key%Sdim,Col=e.Key/Sdim,Terms=e.Value.ToArray()};foreach(var t in l.Terms)l.AxisMask|=1<<t.Axis;Cell[e.Key]=l;ByCol[l.Col].Add(l);Count+=l.Terms.Length;}
        }
    }
    static void Append(Dictionary<int,List<Term>> z,int key,int axis,BigInteger value){
        List<Term> l;if(!z.TryGetValue(key,out l)){l=new List<Term>();z[key]=l;}l.Add(new Term(axis,value));
    }
    static Switch FormSwitch(M mx){
        var v=new Switch(N);var grid=new Dictionary<int,List<Term>>();v.Den=mx.Den;
        for(int ax=0;ax<11;ax++)for(int c=0;c<N;c++){
            int dd=B21Coupled.D[1][c];var di=B21Mixed.Wedge[Dual[ax]][dd];
            foreach(var q in di){
                int sg=B21Coupled.S[1][c]*q.Value;
                foreach(var e in mx.Rows[q.Col])Append(grid,c*Sdim+e.Col,ax,sg*e.Value);
            }
        }
        v.Finish(grid);return v;
    }
    static Switch GravSwitch(BinaryReader r){
        var z=new M[12];BigInteger den=1;
        for(int j=0;j<12;j++){z[j]=B21Mixed.ReadMat(r,Sdim);if(z[j].Count>0)den=B21Mixed.Lcm(den,z[j].Den);}
        var v=new Switch(67);v.Den=den;var grid=new Dictionary<int,List<Term>>();
        for(int j=0;j<12;j++){
            var a=z[j];var sc=den/a.Den;int axis=j==0?11:j-1;
            for(int i=0;i<Sdim;i++){
                BigInteger tr=0;foreach(var e in a.Rows[i]){
                    var value=sc*e.Value;Append(grid,e.Col*Sdim+i,axis,value);if(Eta[e.Col])tr+=value;
                }
                if(!tr.IsZero)Append(grid,66*Sdim+i,axis,tr);
            }
        }
        v.Finish(grid);return v;
    }
    static Block[,] Even=new Block[128,2];static Switch[,,] Odd=new Switch[2,128,2];
    static Group[][] R=new Group[Sdim][];static Group[] Rlookup=new Group[Sdim*Sdim];
    static B21Moment Moment;static int[] Map=new int[77*12*11*11],PossibleB=new int[77],PossibleC=new int[77*12],PossibleR=new int[77*12*11];static int[][] Mom=new int[128][],Ext=new int[2][];
    static void Prepare(string[] a){
        B21Mixed.Load(a[0]);B21Coupled.Metrics();int hi=0;for(int i=0;i<11;i++)for(int j=i;j<11;j++)Eta[hi++]=Dual[i]==j;
        using(var f=B21Mixed.Zipped(a[1]))using(var g=B21Mixed.Zipped(a[2])){
            for(int m=0;m<128;m++){
                if(m%8==0)B21Mixed.Control();B21Mixed.ReadMat(f,N);var hc=new M[11];var cc=new M[77];
                for(int i=0;i<11;i++)hc[i]=B21Coupled.Extend(B21Mixed.ReadMat(f,N),0,1,true,-1);
                for(int i=0;i<77;i++)cc[i]=B21Mixed.ReadMat(f,N);
                Even[m,0]=B21ThreeForm.Build(hc);Even[m,1]=B21ThreeForm.Build(cc);
                for(int l=0;l<2;l++)Odd[l,m,0]=GravSwitch(g);
            }
        }
        using(var f=B21Mixed.Zipped(a[3]))for(int l=0;l<2;l++)for(int m=0;m<128;m++)Odd[l,m,1]=FormSwitch(B21Mixed.ReadMat(f,330));
        for(int i=0;i<Sdim;i++){
            var table=new Dictionary<int,List<Term>>();
            for(int axis=0;axis<11;axis++)foreach(var e in B21Mixed.Spin[axis][i])Append(table,e.Col,axis,e.Value);
            var groups=new List<Group>();
            foreach(var p in table){var z=new Group{Row=i,Col=p.Key,Terms=p.Value.ToArray()};foreach(var t in z.Terms)z.AxisMask|=1<<t.Axis;groups.Add(z);Rlookup[Sdim*i+p.Key]=z;}
            R[i]=groups.ToArray();
        }
        Moment=new B21Moment(a[4]);for(int i=0;i<Map.Length;i++)Map[i]=-1;
        for(int i=0;i<Moment.Codes[0].Length;i++){
            int code=Moment.Codes[0][i];Map[code]=i;int ab=code/121,abc=code/11;
            PossibleR[abc]|=1<<(code%11);PossibleC[ab]|=1<<(abc%11);PossibleB[ab/12]|=1<<(ab%12);
        }
        var pms=File.ReadAllLines(a[5]);for(int m=0;m<128;m++)Mom[m]=Array.ConvertAll(pms[m].Split(' '),int.Parse);
        for(int l=0;l<2;l++)Ext[l]=Array.ConvertAll(pms[128+l].Split(' '),int.Parse);
    }
    static void Add(Group a,Group b,Group c,Group r,int sg,BigInteger[] sums){
        foreach(var at in a.Terms){
            if((PossibleB[at.Axis]&b.AxisMask)==0)continue;
            foreach(var bt in b.Terms){
            int abKey=12*at.Axis+bt.Axis;if((PossibleC[abKey]&c.AxisMask)==0)continue;
            int baseKey=11*abKey;BigInteger ab=0;bool first=false;
            foreach(var ct in c.Terms){
                int abcKey=baseKey+ct.Axis;if((PossibleR[abcKey]&r.AxisMask)==0)continue;
                int code=11*abcKey;BigInteger abc=0;bool used=false;
                foreach(var rt in r.Terms){
                    int ind=Map[code+rt.Axis];if(ind<0)continue;
                    if(!first){ab=sg*at.Value*bt.Value;first=true;}
                    // The final form-spin switch is at -k in the reciprocal convention.
                    if(!used){abc=-ab*ct.Value;used=true;}
                    sums[ind]+=abc*rt.Value;
                }
            }
        }
        }
    }
    static void Compute(StreamWriter w,int v,int mask,int leg,int field){
        int lm=leg==0?mask:127^v^mask,rm=127^v^lm;
        var A=Even[v,field];var B=Odd[leg,lm,field];var C=Odd[1-leg,rm,1];int nz=0;long cycles=0;BigInteger total=0;
        var d=A.Den*B.Den*C.Den*(field==0?9:1);
        if(A.Count>0&&B.Count>0&&C.Count>0){
            var p=Mom[v];var P=new int[11];for(int i=0;i<11;i++)P[i]=-Ext[1-leg][i]-Mom[rm][i];
            var weights=Moment.At(p,P)[0];var sums=new BigInteger[weights.Length];
            var dc=B21Coupled.D[1];var df=B21Coupled.D[field];var sc=B21Coupled.S[1];var sf=B21Coupled.S[field];
            for(int i=0;i<df.Length;i++)foreach(var a in A.ByRow[i]){
                int cc=dc[a.Col],sg=sf[i]*sc[a.Col];var right=C.ByCol[cc];
                if(right.Count==0)continue;
                foreach(var b in B.ByCol[df[i]]){
                    var rs=R[b.Row];
                    if(rs.Length<=right.Count){
                        foreach(var t in rs){var c=C.Cell[cc*Sdim+t.Col];if(c!=null){Add(a,b,c,t,sg,sums);cycles++;}}
                    }else{
                        foreach(var c in right){var t=Rlookup[b.Row*Sdim+c.Row];if(t!=null){Add(a,b,c,t,sg,sums);cycles++;}}
                    }
                }
            }
            for(int i=0;i<weights.Length;i++)if(!sums[i].IsZero){
                if(nz==0&&(v==32||v==33||v==96||v==127))
                    w.WriteLine("q {0} {1} {2} {3} {4} {5} {6}",v,mask,leg,field,Moment.Codes[0][i],sums[i],d);
                nz++;total+=sums[i]*weights[i];
            }
        }
        w.WriteLine("s {0} {1} {2} {3} {4} {5} {6} {7}",v,mask,leg,field,nz,cycles,total,d*Moment.Den);
    }
    static int Main(string[] a){
        try{
            Prepare(a);
            foreach(int v in Array.ConvertAll(a[7].Split(','),int.Parse)){
                B21Mixed.Control();var t=Stopwatch.StartNew();int rem=127^v;
                using(var w=new StreamWriter(Path.Combine(a[6],"v"+v.ToString("D3")+".txt"))){
                    for(int mask=rem;;mask=(mask-1)&rem){
                        B21Mixed.Control();for(int l=0;l<2;l++){
                            Compute(w,v,mask,l,0);
                            if(v==32||v==96||v==127)Compute(w,v,mask,l,1);
                        }
                        if(mask==0)break;
                    }
                }
                Console.WriteLine("odd metric pure mask {0} in {1:F2}s",v,t.Elapsed.TotalSeconds);
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
