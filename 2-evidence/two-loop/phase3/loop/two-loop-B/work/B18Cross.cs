// Exact traces on the uniform weight via Newton's identity for h_m[p_k].
// One-cycles use ordinary Pieri. Longer cycles remove rim hooks backwards.
// Input lines: particle count, uniform weight, and the rows of the Schur shape.
using System;
using System.Collections.Generic;
using System.IO;

public class B18Cross {
    const int Rows=9;
    static int weight;
    static Dictionary<int, Dictionary<ulong,long>> traceCache;
    static Dictionary<long, Dictionary<ulong,long>> newtonCache;
    static readonly ulong vacuum=(1UL<<Rows)-1;

    static void Control() {
        foreach(string d in new[]{"..","../.."})
            foreach(string s in new[]{"STOP","PAUSE"})
                if(File.Exists(Path.Combine(d,s))) throw new Exception(s);
    }
    static int Pop(ulong x) {
        int z=0;
        while(x!=0){x &= x-1; z++;}
        return z;
    }
    static ulong Make(string[] row) {
        ulong z=0;
        for(int i=0;i<Rows;i++) {
            int a=(i+2<row.Length) ? Int32.Parse(row[i+2]) : 0;
            z |= 1UL << (a+Rows-1-i);
        }
        return z;
    }
    static int[] Beads(ulong z) {
        int[] b=new int[Rows];
        int j=0;
        for(int i=0;z!=0;i++,z>>=1) if((z&1)!=0)b[j++]=i;
        if(j!=Rows)throw new Exception("corrupt partition");
        return b;
    }
    static long Strip(int[] b,int j,int remaining,ulong result,int tail) {
        if(j<0) return remaining==0 ? Trace(result,tail) : 0;
        // Residual lambda_j must interlace lambda_{j+1}.
        int lower=(j==0 ? 0 : b[j-1]+1);
        int bound=Math.Min(b[j]-lower,remaining);
        long val=0;
        for(int d=0;d<=bound;d++)
            val=checked(val+Strip(b,j-1,remaining-d,result | (1UL<<(b[j]-d)),tail));
        return val;
    }
    static long Newton(ulong sh,int k,int rem,int tail) {
        if(rem==0)return Trace(sh,tail);
        long code=((long)tail*16+k)*16+rem;
        Dictionary<ulong,long> memo;
        if(!newtonCache.TryGetValue(code,out memo))
            newtonCache.Add(code,memo=new Dictionary<ulong,long>());
        long saved;
        if(memo.TryGetValue(sh,out saved))return saved;
        long tot=0;
        for(int d=1;d<=rem;d++) {
            int span=k*d;
            ulong available=(sh>>span) & ~sh;
            while(available!=0) {
                ulong newbit=available & (~available+1);
                available^=newbit;
                ulong oldbit=newbit<<span;
                long sub=Newton(sh^newbit^oldbit,k,rem-d,tail);
                int sign=Pop(sh & (oldbit-2*newbit))%2;
                tot=checked(tot+(sign==0?sub:-sub));
            }
        }
        if(tot%rem!=0)throw new Exception("nonintegral Newton step");
        saved=tot/rem;
        memo.Add(sh,saved);
        return saved;
    }
    static long Trace(ulong sh,int type) {
        if(type==0)return sh==vacuum?1:0;
        Dictionary<ulong,long> memo;
        if(!traceCache.TryGetValue(type,out memo))
            traceCache.Add(type,memo=new Dictionary<ulong,long>());
        long val;
        if(memo.TryGetValue(sh,out val))return val;
        int k=type%10,tail=type/10;
        val=(k==1)?Strip(Beads(sh),Rows-1,weight,0,tail):Newton(sh,k,weight,tail);
        memo.Add(sh,val);
        return val;
    }
    static void Types(int rest,int min,int code,List<int> types) {
        if(rest==0){types.Add(code);return;}
        for(int k=min;k<=rest;k++)Types(rest-k,k,10*code+k,types);
    }
    static void Run() {
        List<string[]> queries=new List<string[]>();
        string line;
        while((line=Console.ReadLine())!=null)
            if(line.Trim().Length!=0)queries.Add(line.Split(new[]{' '},StringSplitOptions.RemoveEmptyEntries));
        queries.Sort(delegate(string[] a,string[] b){return Int32.Parse(a[1]).CompareTo(Int32.Parse(b[1]));});
        int previous=-1,index=0;
        foreach(string[] q in queries){
            if(index++%15==0)Control();
            int n=Int32.Parse(q[0]);weight=Int32.Parse(q[1]);
            if(weight!=previous) {
                traceCache=new Dictionary<int,Dictionary<ulong,long>>();
                newtonCache=new Dictionary<long,Dictionary<ulong,long>>();
                previous=weight;
            }
            List<int> cycles=new List<int>();
            Types(n,1,0,cycles);
            var data=new System.Text.StringBuilder();
            data.Append(String.Join(" ",q));data.Append(" |");
            ulong sh=Make(q);
            foreach(int c in cycles){data.Append(" ");data.Append(c);data.Append(":");data.Append(Trace(sh,c));}
            Console.WriteLine(data.ToString());
        }
    }
    public static void Main() {
        try { Run(); }
        catch(Exception ex) { Console.Error.WriteLine(ex); Environment.ExitCode=2; }
    }
}
