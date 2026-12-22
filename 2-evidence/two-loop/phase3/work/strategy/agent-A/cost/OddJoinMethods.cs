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
    static void Bench(int[] item){
        int v=item[0], mask=item[1], leg=item[2],field=item[3];
        int lm=leg==0?mask:127^v^mask,rm=127^v^lm;
        var a=Even[v,field];var b=Odd[leg,lm,field];var c=Odd[1-leg,rm,1];
        var p=Mom[v];var P=new int[11];for(int i=0;i<11;i++)P[i]=-Ext[1-leg][i]-Mom[rm][i];
        var weights=Moment.At(p,P)[0];for(int i=0;i<weights.Length;i++)AllowedCR[Moment.Codes[0][i]%121]=true;
        var times=new double[3];var ctimes=new double[3];
        var proc=Process.GetCurrentProcess();BigInteger[] reference=null;
        int nz=0;long cycles=0;BigInteger total=0;
        for(int method=0;method<3;method++){
            B21Mixed.Control();
            var timer=Stopwatch.StartNew();var before=proc.TotalProcessorTime;
            var got=method==0?Direct(a,b,c,field,out cycles):Joined(a,b,c,field,method==2);
            times[method]=timer.Elapsed.TotalSeconds;ctimes[method]=(proc.TotalProcessorTime-before).TotalSeconds;
            if(method==0){
                reference=got;for(int i=0;i<got.Length;i++)if(!got[i].IsZero){nz++;total+=got[i]*weights[i];}
            } else for(int i=0;i<got.Length;i++)if(got[i]!=reference[i]) throw new Exception("coefficient "+i);
        }
        var den=a.Den*b.Den*c.Den*(field==0?9:1)*Moment.Den;
        Console.WriteLine("BENCH {0} {1} {2} {3} {4} {5} {6} {7} {8} {9} {10} {11} {12} {13} {14} {15} {16}",
            v,mask,leg,field,nz,cycles,total,den,RightBuilds,RightCycles,weights.Length,
            times[0],times[1],times[2],ctimes[0],ctimes[1],ctimes[2]);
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
