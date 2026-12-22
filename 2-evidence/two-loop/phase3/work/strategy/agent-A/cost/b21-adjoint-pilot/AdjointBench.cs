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
    sealed class ScalarMemo {
        internal Switch C;
        internal RightPair[] Cells=new RightPair[N*Sdim];
    }
    static ScalarMemo S0=new ScalarMemo(),S1=new ScalarMemo(),S2=new ScalarMemo(),S3=new ScalarMemo();
    static long CountPairs,CountScalar,CountHit,CountLeft,CountLive;
    static BigInteger WeightGcd(BigInteger[] weights) {
        BigInteger gcd=0;
        foreach(var v in weights)if(!v.IsZero)gcd=BigInteger.GreatestCommonDivisor(gcd,BigInteger.Abs(v));
        return gcd.IsZero?BigInteger.One:gcd;
    }
    static RightPair SharedPair(ScalarMemo cache,Switch c,int col,int u){
        int k=col*Sdim+u;
        if(cache.Cells[k]==null){cache.Cells[k]=MakeRight(c,col,u);CountPairs++;}
        return cache.Cells[k];
    }
    static BigInteger PriceRight(RightPair r,int ab,BigInteger[] wt){
        BigInteger q=0;int offset=121*ab;
        for(int k=0;k<r.Axis.Length;k++){
            int ix=Map[offset+r.Axis[k]];if(ix>=0)q+=wt[ix]*r.Value[k];
        }
        CountScalar++;return q;
    }
    static BigInteger MemoPrice(Dictionary<int,BigInteger> cache,int id,RightPair r,int ab,BigInteger[] wt){
        BigInteger v;if(cache.TryGetValue(id,out v)){CountHit++;return v;}
        v=PriceRight(r,ab,wt);cache.Add(id,v);return v;
    }
    static BigInteger ContractScalar(Block a,Switch b,Switch c,int field,BigInteger[] weights,
                                     int method,ref ScalarMemo cache){
        if(!Object.ReferenceEquals(cache.C,c))cache=new ScalarMemo{C=c};
        CountPairs=CountScalar=CountHit=CountLeft=CountLive=0;
        var dc=B21Coupled.D[1];var sc=B21Coupled.S[1];var df=B21Coupled.D[field];var sf=B21Coupled.S[field];
        var memo=new Dictionary<int,BigInteger>();var left=method==3?new Dictionary<int,BigInteger>():null;
        BigInteger sum=0,gcd=WeightGcd(weights);var wt=new BigInteger[weights.Length];
        for(int i=0;i<wt.Length;i++)wt[i]=weights[i]/gcd;
        for(int i=0;i<df.Length;i++)foreach(var g in a.ByRow[i]){
            int col=dc[g.Col],sign=sf[i]*sc[g.Col];if(c.ByCol[col].Count==0)continue;
            foreach(var at in g.Terms){
                int possible=PossibleB[at.Axis];BigInteger internalSum=0;
                foreach(var h in b.ByCol[df[i]]){
                    if((possible&h.AxisMask)==0)continue;
                    var r=SharedPair(cache,c,col,h.Row);if(r.Axis.Length==0)continue;
                    int key=col*Sdim+h.Row;
                    foreach(var bt in h.Terms){
                        int ab=12*at.Axis+bt.Axis;if(PossibleC[ab]==0)continue;
                        int id=key*(77*12)+ab;CountLeft++;
                        if(method==3){
                            BigInteger t;left.TryGetValue(id,out t);left[id]=t+sign*at.Value*bt.Value;continue;
                        }
                        var val=MemoPrice(memo,id,r,ab,wt);if(val.IsZero)continue;
                        CountLive++;
                        if(method==4)internalSum+=bt.Value*val;
                        else sum-=sign*at.Value*bt.Value*val;
                    }
                }
                if(method==4&&!internalSum.IsZero)sum-=sign*at.Value*internalSum;
            }
        }
        if(method==3)foreach(var lt in left){
            if(lt.Value.IsZero)continue;
            int key=lt.Key/(77*12),ab=lt.Key%(77*12);var q=PriceRight(cache.Cells[key],ab,wt);
            if(!q.IsZero){sum-=lt.Value*q;CountLive++;}
        }
        return sum*gcd;
    }
sealed class Envelope {
        internal int[] Mask=new int[N*Sdim];
        internal List<int>[] ByCol=new List<int>[N];
        internal int Slots;
        internal Envelope(Switch[] basis){
            for(int col=0;col<N;col++)ByCol[col]=new List<int>();
            foreach(var sw in basis)for(int col=0;col<N;col++)foreach(var g in sw.ByCol[col]){
                int k=col*Sdim+g.Row;
                if(Mask[k]==0)ByCol[col].Add(g.Row);
                foreach(var t in g.Terms){
                    int bit=1<<t.Axis;if((bit&Mask[k])==0)Slots++;Mask[k]|=bit;
                }
            }
        }
    }
    static Switch PhysicalSwitch(string line){
        var ar=Array.ConvertAll(line.Split(' '),BigInteger.Parse);if(ar.Length!=Sdim)throw new Exception("physical wave dimension");
        var m=new M(1);var r=new List<B21Mixed.Entry>();
        for(int i=0;i<Sdim;i++)if(!ar[i].IsZero)r.Add(new B21Mixed.Entry(i,ar[i]));
        m.Rows[0]=r.ToArray();m.Count=r.Count;return FormSwitch(B21Mixed.Flat(m));
    }
    static void Equality(Switch a,Switch b){
        if(a.Count!=b.Count||a.Den!=b.Den)throw new Exception("original right size or normalization");
        for(int col=0;col<N;col++)foreach(var g in a.ByCol[col]){
            var h=b.Cell[col*Sdim+g.Row];if(h==null||h.AxisMask!=g.AxisMask||g.Terms.Length!=h.Terms.Length)throw new Exception("original right support");
            foreach(var t in g.Terms){
                bool ok=false;foreach(var u in h.Terms)if(t.Axis==u.Axis&&t.Value==u.Value)ok=true;
                if(!ok)throw new Exception("original right coefficient");
            }
        }
    }
    static Dictionary<int,BigInteger>[] LeftBank(Block a,Switch b,int field){
        var dc=B21Coupled.D[1];var df=B21Coupled.D[field];var sc=B21Coupled.S[1];var sf=B21Coupled.S[field];
        var z=new Dictionary<int,BigInteger>[N*Sdim];
        for(int i=0;i<df.Length;i++)foreach(var g in a.ByRow[i]){
            int col=dc[g.Col],sign=sc[g.Col]*sf[i];
            foreach(var h in b.ByCol[df[i]]){
                int k=col*Sdim+h.Row;
                foreach(var at in g.Terms){
                    if((PossibleB[at.Axis]&h.AxisMask)==0)continue;
                    foreach(var bt in h.Terms){
                        int ab=12*at.Axis+bt.Axis;if(PossibleC[ab]==0)continue;
                        if(z[k]==null)z[k]=new Dictionary<int,BigInteger>();
                        BigInteger val;z[k].TryGetValue(ab,out val);z[k][ab]=val+sign*at.Value*bt.Value;
                    }
                }
            }
        }
        return z;
    }
    static void Scatter(Dictionary<int,BigInteger> left,BigInteger[] w,BigInteger[] cache,bool[] got,Group rg,
                        int mask,int target,BigInteger[] ans){
        for(int ct=0;mask!=0;ct++,mask>>=1)if((mask&1)!=0){
            BigInteger sum=0;
            foreach(var rt in rg.Terms){
                int cr=11*ct+rt.Axis;
                if(!got[cr]){
                    BigInteger v=0;
                    foreach(var z in left){
                        int ix=Map[121*z.Key+cr];if(ix>=0&&!z.Value.IsZero)v+=z.Value*w[ix];
                    }
                    cache[cr]=v;got[cr]=true;
                }
                if(!cache[cr].IsZero)sum+=rt.Value*cache[cr];
            }
            ans[target+ct]-=sum;
        }
    }
    static BigInteger[] Reverse(Block a,Switch b,int field,BigInteger[] weights,Envelope env,Switch[] bank){
        BigInteger gcd=WeightGcd(weights);var w=Array.ConvertAll(weights,x=>x/gcd);
        var left=LeftBank(a,b,field);var ans=new BigInteger[N*Sdim*11];
        var v=new BigInteger[121];var seen=new bool[121];
        for(int k=0;k<left.Length;k++){
            var l=left[k];if(l==null)continue;int col=k/Sdim,u=k%Sdim;
            Array.Clear(seen,0,121);var target=env.ByCol[col];
            if(R[u].Length<=target.Count){foreach(var r in R[u]){
                int t=col*Sdim+r.Col;int mask=env.Mask[t];if(mask!=0)Scatter(l,w,v,seen,r,mask,11*t,ans);
            }}else{foreach(int q in target){
                var r=Rlookup[u*Sdim+q];int t=col*Sdim+q;if(r!=null)Scatter(l,w,v,seen,r,env.Mask[t],11*t,ans);
            }}
        }
        var values=new BigInteger[bank.Length];
        for(int s=0;s<bank.Length;s++){
            var sw=bank[s];BigInteger num=0;
            for(int col=0;col<N;col++)foreach(var g in sw.ByCol[col]){
                int t=11*(col*Sdim+g.Row);
                foreach(var ct in g.Terms)if(!ans[t+ct.Axis].IsZero)num+=ct.Value*ans[t+ct.Axis];
            }
            values[s]=num*gcd;
        }
        return values;
    }
    static void Batch(string[] args){
        var setup=Stopwatch.StartNew();int leg=Cases[0][2];var text=File.ReadAllLines(args[7]);
        int d=(text.Length-1)/2;string mode=args[8];var bank=new Switch[d];var original=PhysicalSwitch(text[0]);
        Equality(original,Odd[1-leg,0,1]);
        for(int i=0;i<d;i++)bank[i]=PhysicalSwitch(text[1+i+(mode=="mixed"?d:0)]);
        var env=new Envelope(bank);var scalar=new BigInteger[Cases.Length,d];var adj=new BigInteger[Cases.Length,d];
        var weights=new BigInteger[Cases.Length][];var aa=new Block[Cases.Length];var bb=new Switch[Cases.Length];var golden=new BigInteger[Cases.Length];
        foreach(int code in Moment.Codes[0])AllowedCR[code%121]=true;
        for(int j=0;j<Cases.Length;j++){
            var row=Cases[j];int mask=row[1],f=row[3],v=row[0];int lm=leg==0?mask:127^v^mask,rm=127^v^lm;
            if(row[2]!=leg||rm!=0)throw new Exception("requires one bare right wave");
            aa[j]=Even[v,f];bb[j]=Odd[leg,lm,f];int[] P=Array.ConvertAll(Ext[1-leg],x=>-x);
            weights[j]=Moment.At(Mom[v],P)[0];long cy;int nz=0;BigInteger sum=0;
            var direct=Direct(aa[j],bb[j],original,f,out cy);
            for(int k=0;k<direct.Length;k++)if(!direct[k].IsZero){nz++;sum+=direct[k]*weights[j][k];}
            golden[j]=sum;var den=aa[j].Den*bb[j].Den*original.Den*(f==0?9:1)*Moment.Den;
            Console.WriteLine("ORIGINAL "+String.Join(" ",row)+" "+nz+" "+cy+" "+sum+" "+den);
        }
        Console.WriteLine("SETUP "+d+" "+env.Slots+" "+setup.Elapsed.TotalSeconds);
        var proc=Process.GetCurrentProcess();var tim=Stopwatch.StartNew();var cpu=proc.TotalProcessorTime;
        for(int s=0;s<d;s++){
            B21Mixed.Control();var cache=new ScalarMemo();
            for(int j=0;j<Cases.Length;j++)scalar[j,s]=ContractScalar(aa[j],bb[j],bank[s],Cases[j][3],weights[j],4,ref cache);
        }
        Console.WriteLine("SEQUENTIAL "+tim.Elapsed.TotalSeconds+" "+(proc.TotalProcessorTime-cpu).TotalSeconds);
        tim.Restart();cpu=proc.TotalProcessorTime;
        for(int j=0;j<Cases.Length;j++){
            B21Mixed.Control();var values=Reverse(aa[j],bb[j],Cases[j][3],weights[j],env,bank);
            for(int s=0;s<d;s++)adj[j,s]=values[s];
        }
        Console.WriteLine("REVERSE "+tim.Elapsed.TotalSeconds+" "+(proc.TotalProcessorTime-cpu).TotalSeconds);
        for(int j=0;j<Cases.Length;j++){
            var den=aa[j].Den*bb[j].Den*(Cases[j][3]==0?9:1)*Moment.Den;
            for(int s=0;s<d;s++){
                if(scalar[j,s]!=adj[j,s])throw new Exception("new physical integral "+j+" "+s);
                Console.WriteLine("VALUE "+j+" "+s+" "+adj[j,s]+" "+den*bank[s].Den);
            }
        }
    }
    static int Main(string[] a){
        try{
            System.Threading.Thread.CurrentThread.CurrentCulture=System.Globalization.CultureInfo.InvariantCulture;
            Process.GetCurrentProcess().PriorityClass=ProcessPriorityClass.BelowNormal;
            Cases=Array.ConvertAll(a[6].Split(';'),s=>Array.ConvertAll(s.Split(','),int.Parse));
            var watch=Stopwatch.StartNew();Prepare(a);Console.WriteLine("PREP "+watch.Elapsed.TotalSeconds);Batch(a);return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
