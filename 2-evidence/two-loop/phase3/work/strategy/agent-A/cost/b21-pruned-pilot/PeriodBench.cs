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

        var needA=new bool[128,2];var needB=new bool[2,128,2];
        foreach(var row in Cases){
            int v=row[0],m=row[1],leg=row[2],f=row[3];
            int lm=leg==0?m:127^v^m, rm=127^v^lm;
            needA[v,f]=true;needB[leg,lm,f]=true;needB[1-leg,rm,1]=true;
        }
        using(var f=B21Mixed.Zipped(a[1]))using(var g=B21Mixed.Zipped(a[2])){
            for(int m=0;m<128;m++){
                if(m%8==0) B21Mixed.Control();
                SkipMatrix(f,N);
                if(needA[m,0]){
                    var hc=new M[11];
                    for(int j=0;j<11;j++)hc[j]=B21Coupled.Extend(B21Mixed.ReadMat(f,N),0,1,true,-1);
                    Even[m,0]=B21ThreeForm.Build(hc);
                }else for(int j=0;j<11;j++)SkipMatrix(f,N);
                if(needA[m,1]){
                    var cc=new M[77];for(int j=0;j<77;j++)cc[j]=B21Mixed.ReadMat(f,N);
                    Even[m,1]=B21ThreeForm.Build(cc);
                }else for(int j=0;j<77;j++)SkipMatrix(f,N);
                for(int l=0;l<2;l++){
                    if(needB[l,m,0]) Odd[l,m,0]=GravSwitch(g);
                    else for(int j=0;j<12;j++)SkipMatrix(g,Sdim);
                }
            }
        }
        using(var f=B21Mixed.Zipped(a[3]))for(int l=0;l<2;l++)for(int m=0;m<128;m++)
            if(needB[l,m,1]) Odd[l,m,1]=FormSwitch(B21Mixed.ReadMat(f,330));
            else SkipMatrix(f,330);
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

    static byte[] Scratch=new byte[4096];
    static void SkipInteger(BinaryReader r){
        int n=r.ReadInt32();
        while(n>0){int k=r.Read(Scratch,0,Math.Min(n,Scratch.Length)); if(k<=0)throw new EndOfStreamException();n-=k;}
    }
    static void SkipMatrix(BinaryReader r,int nr){
        SkipInteger(r);
        for(int i=0;i<nr;i++){
            int n=r.ReadInt32();
            for(int j=0;j<n;j++){r.ReadInt32();SkipInteger(r);}
        }
    }
// Methods inserted into a private build of the historical B21OddMetric graph.
    sealed class RightPair {
        internal int[] Axis;
        internal BigInteger[] Value;
    }
    static bool[] AllowedCR = new bool[121];
    static int RightBuilds;
    static long RightCycles;
    static RightPair MakeRight(Switch c, int col, int u) {
        var sums=new BigInteger[121];
        var right=c.ByCol[col];
        if (right.Count>0) {
            foreach (var r in R[u]) {
                var g=c.Cell[col*Sdim+r.Col];
                if (g==null) continue;
                RightCycles++;
                foreach (var ct in g.Terms) foreach (var rt in r.Terms) {
                    int q=11*ct.Axis+rt.Axis;
                    if (!AllowedCR[q]) continue;
                    sums[q]+=ct.Value*rt.Value;
                }
            }
        }
        var axes=new List<int>(); var values=new List<BigInteger>();
        for (int q=0;q<sums.Length;q++) if (!sums[q].IsZero) {
            axes.Add(q); values.Add(sums[q]);
        }
        RightBuilds++;
        return new RightPair {Axis=axes.ToArray(), Value=values.ToArray()};
    }
    static void FactorStep(BigInteger ab, int abAxis, RightPair rc, BigInteger[] result) {
        if(ab.IsZero) return;
        int offset=121*abAxis;
        for(int k=0;k<rc.Axis.Length;k++){
            int ix=Map[offset+rc.Axis[k]];
            if(ix>=0) result[ix]-=ab*rc.Value[k];
        }
    }
    static BigInteger[] Joined(Block a, Switch b, Switch c, int field, bool factorLeft) {
        var dc=B21Coupled.D[1]; var df=B21Coupled.D[field];
        var sc=B21Coupled.S[1]; var sf=B21Coupled.S[field];
        var right=new RightPair[N*Sdim];
        var left=factorLeft ? new Dictionary<int,BigInteger>[N*Sdim] : null;
        var result=new BigInteger[Moment.Codes[0].Length];
        RightBuilds=0; RightCycles=0;
        for (int i=0;i<df.Length;i++) foreach (var g in a.ByRow[i]){
            int col=dc[g.Col];
            int sign=sf[i]*sc[g.Col];
            if(c.ByCol[col].Count==0) continue;
            foreach(var h in b.ByCol[df[i]]){
                int key=Sdim*col+h.Row;
                var rc=right[key] ?? (right[key]=MakeRight(c,col,h.Row));
                if(rc.Axis.Length==0) continue;
                foreach(var at in g.Terms) {
                    if ((PossibleB[at.Axis]&h.AxisMask)==0) continue;
                    foreach(var bt in h.Terms){
                        int abKey=12*at.Axis+bt.Axis;
                        if(PossibleC[abKey]==0) continue;
                        var ab=sign*at.Value*bt.Value;
                        if (factorLeft){
                            var joined=left[key] ?? (left[key]=new Dictionary<int,BigInteger>());
                            BigInteger old;
                            joined.TryGetValue(abKey,out old);
                            joined[abKey]=old+ab;
                        } else FactorStep(ab,abKey,rc,result);
                    }
                }
            }
        }
        if(factorLeft){
            for(int key=0;key<left.Length;key++){
                var l=left[key]; if(l==null) continue;
                foreach(var t in l) FactorStep(t.Value,t.Key,right[key],result);
            }
        }
        return result;
    }
    static BigInteger[] Direct(Block a, Switch b, Switch c, int field, out long cycles){
        var result=new BigInteger[Moment.Codes[0].Length];cycles=0;
        var dc=B21Coupled.D[1];var df=B21Coupled.D[field];
        var sc=B21Coupled.S[1];var sf=B21Coupled.S[field];
        for(int i=0;i<df.Length;i++) foreach(var ag in a.ByRow[i]){
            int cc=dc[ag.Col],sg=sf[i]*sc[ag.Col];var right=c.ByCol[cc];
            if(right.Count==0)continue;
            foreach(var bg in b.ByCol[df[i]]){
                var rs=R[bg.Row];
                if(rs.Length<=right.Count){
                    foreach(var t in rs){var cg=c.Cell[cc*Sdim+t.Col];if(cg!=null){Add(ag,bg,cg,t,sg,result);cycles++;}}
                }else{
                    foreach(var cg in right){var t=Rlookup[bg.Row*Sdim+cg.Row];if(t!=null){Add(ag,bg,cg,t,sg,result);cycles++;}}
                }
            }
        }
        return result;
    }
    static int[][] Cases;
    sealed class Ray : IEquatable<Ray> {
        internal int[] Axis; internal BigInteger[] Values; internal int Hash;
        internal Dictionary<int,BigInteger> Left = new Dictionary<int,BigInteger>();
        public bool Equals(Ray x) {
            if(x==null || x.Hash!=Hash || x.Axis.Length!=Axis.Length)return false;
            for(int i=0;i<Axis.Length;i++)if(Axis[i]!=x.Axis[i] || Values[i]!=x.Values[i])return false;
            return true;
        }
        public override bool Equals(object x){return Equals(x as Ray);}
        public override int GetHashCode(){return Hash;}
    }
    sealed class WeightedRay {
        internal Ray Key; internal BigInteger Scale;
    }
    static int RayCount,UsedPairs,ActivePeriods;
    static WeightedRay CompressRight(RightPair pair,Dictionary<Ray,Ray> bank) {
        if(pair.Axis.Length==0)return new WeightedRay();
        BigInteger g=BigInteger.Abs(pair.Value[0]);
        for(int j=1;j<pair.Value.Length && !g.IsOne;j++)g=BigInteger.GreatestCommonDivisor(g,BigInteger.Abs(pair.Value[j]));
        if(pair.Value[0].Sign<0)g=-g;
        var v=new BigInteger[pair.Value.Length];int hash=486187739;
        for(int j=0;j<v.Length;j++){
            v[j]=pair.Value[j]/g;
            unchecked {hash=31*(31*hash+pair.Axis[j])+v[j].GetHashCode();}
        }
        var newKey=new Ray{Axis=pair.Axis,Values=v,Hash=hash};Ray ray;
        if(!bank.TryGetValue(newKey,out ray)){ray=newKey;bank.Add(ray,ray);}
        return new WeightedRay{Key=ray,Scale=g};
    }
    static BigInteger[] Clustered(Block a, Switch b, Switch c,int field) {
        var dc=B21Coupled.D[1];var df=B21Coupled.D[field];
        var sc=B21Coupled.S[1];var sf=B21Coupled.S[field];
        var cells=new WeightedRay[N*Sdim];var bank=new Dictionary<Ray,Ray>();
        var result=new BigInteger[Moment.Codes[0].Length];
        RightBuilds=0;RightCycles=0;UsedPairs=0;
        for(int i=0;i<df.Length;i++)foreach(var g in a.ByRow[i]){
            int col=dc[g.Col],sg=sf[i]*sc[g.Col];
            if(c.ByCol[col].Count==0)continue;
            foreach(var h in b.ByCol[df[i]]){
                int key=Sdim*col+h.Row;WeightedRay item=cells[key];
                foreach(var at in g.Terms){
                    if((PossibleB[at.Axis]&h.AxisMask)==0)continue;
                    foreach(var bt in h.Terms){
                        int ab=12*at.Axis+bt.Axis;if(PossibleC[ab]==0)continue;
                        if(item==null){item=CompressRight(MakeRight(c,col,h.Row),bank);cells[key]=item;}
                        if(item.Key==null)continue;
                        var left=item.Key.Left;BigInteger prior;left.TryGetValue(ab,out prior);
                        left[ab]=prior+sg*item.Scale*at.Value*bt.Value;UsedPairs++;
                    }
                }
            }
        }
        RayCount=bank.Count;
        foreach(var r in bank.Keys)foreach(var x in r.Left){
            if(x.Value.IsZero)continue;int off=121*x.Key;
            for(int j=0;j<r.Axis.Length;j++){
                int ix=Map[off+r.Axis[j]];if(ix>=0)result[ix]-=x.Value*r.Values[j];
            }
        }
        return result;
    }
    static void ResetMap(BigInteger[] weights,bool restricted) {
        for(int i=0;i<Map.Length;i++)Map[i]=-1;
        Array.Clear(PossibleB,0,PossibleB.Length);Array.Clear(PossibleC,0,PossibleC.Length);
        Array.Clear(PossibleR,0,PossibleR.Length);Array.Clear(AllowedCR,0,AllowedCR.Length);
        ActivePeriods=0;
        for(int i=0;i<weights.Length;i++){
            if(restricted && weights[i].IsZero)continue;
            int code=Moment.Codes[0][i],ab=code/121,abc=code/11;
            Map[code]=i;PossibleB[ab/12]|=1<<(ab%12);PossibleC[ab]|=1<<(abc%11);
            PossibleR[abc]|=1<<(code%11);AllowedCR[code%121]=true;ActivePeriods++;
        }
    }
    static void Bench(int[] item){
        int v=item[0],mask=item[1],leg=item[2],field=item[3];
        int lm=leg==0?mask:127^v^mask,rm=127^v^lm;
        var a=Even[v,field];var b=Odd[leg,lm,field];var c=Odd[1-leg,rm,1];
        var p=Mom[v];var P=new int[11];for(int i=0;i<11;i++)P[i]=-Ext[1-leg][i]-Mom[rm][i];
        var weights=Moment.At(p,P)[0];var times=new double[5];var cpus=new double[5];
        var proc=Process.GetCurrentProcess();BigInteger[] reference=null;long cycles=0,tmp=0;
        int nz=0,needed=0;BigInteger total=0;RayCount=0;
        for(int method=0;method<5;method++){
            B21Mixed.Control();var timer=Stopwatch.StartNew();var tick=proc.TotalProcessorTime;
            ResetMap(weights,method>0);
            BigInteger[] got;
            if(method==0){got=Direct(a,b,c,field,out cycles);}
            else if(method==1){got=Direct(a,b,c,field,out tmp);if(tmp!=cycles)throw new Exception("cycle count");}
            else if(method==2||method==3){got=Joined(a,b,c,field,method==3);}
            else {got=Clustered(a,b,c,field);}
            BigInteger sum=0;for(int i=0;i<got.Length;i++)if(!weights[i].IsZero && !got[i].IsZero)sum+=weights[i]*got[i];
            times[method]=timer.Elapsed.TotalSeconds;cpus[method]=(proc.TotalProcessorTime-tick).TotalSeconds;
            if(method==0){
                reference=got;total=sum;for(int i=0;i<got.Length;i++)if(!got[i].IsZero){nz++;if(!weights[i].IsZero)needed++;}
            }else{
                if(sum!=total)throw new Exception("signed period mismatch");
                for(int i=0;i<got.Length;i++)if(!weights[i].IsZero && reference[i]!=got[i])throw new Exception("active Cartesian "+i);
            }
        }
        var den=a.Den*b.Den*c.Den*(field==0?9:1)*Moment.Den;
        Console.WriteLine("PRUNE "+String.Join(" ",item)+" "+nz+" "+cycles+" "+total+" "+den+" "+weights.Length+" "+ActivePeriods+" "+needed+
            " "+RayCount+" "+RightBuilds+" "+RightCycles+" "+UsedPairs+" "+String.Join(" ",times)+" "+String.Join(" ",cpus));
    }

    static int Main(string[] a){
        try {
            System.Threading.Thread.CurrentThread.CurrentCulture=System.Globalization.CultureInfo.InvariantCulture;
            Process.GetCurrentProcess().PriorityClass=ProcessPriorityClass.BelowNormal;
            Cases=Array.ConvertAll(a[6].Split(';'),s=>Array.ConvertAll(s.Split(','),int.Parse));
            var prep=Stopwatch.StartNew();Prepare(a);Console.WriteLine("PREP {0}",prep.Elapsed.TotalSeconds);
            foreach(var item in Cases) Bench(item);
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
