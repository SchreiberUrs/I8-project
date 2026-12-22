using System;
using System.Collections.Generic;
using System.IO;
using System.Text;

// Adapted from the shared B19 exact stationary tree recurrence. Hard weights are actual arbitrary physical vacua.
class A22FermionTrees {
    static int n, full, rank;
    static int[] sizes, types, live, totals;
    static int[,] w, hard;
    static List<int[]>[] partitions;
    static int[] root = new int[1000];
    static int[,] binomial = new int[10,10];
    static int[,,] allowed = new int[49,49,49];
    static void Check() {
        foreach (string dir in new[]{"",".."})
            foreach (string name in new[]{"STOP","PAUSE"})
                if(File.Exists(Path.Combine(dir,name))) throw new Exception("track control");
    }
    static bool Parent(int h,int c,int f) {
        return (c+f==0 && h>=3) || (c==2 && f==0 && h>=1) || (c==3 && h+f==0)
            || (c==0 && f==2 && h>=1) || (c==1 && f==2) || (c==0 && f==4);
    }
    static int Children(int h,int c,int f) {
        return (Parent(h+1,c,f)?1:0) | (Parent(h,c+1,f)?2:0) | (Parent(h,c,f+1)?4:0);
    }
    static List<int[]> Parts(int set) {
        if(partitions[set]!=null) return partitions[set];
        var result=new List<int[]>();partitions[set]=result;
        if(set==0){result.Add(new int[0]);return result;}
        int least=set&(-set);
        for(int block=set;block>0;block=(block-1)&set) {
            if((block&least)==0)continue;
            foreach(int[] tail in Parts(set^block)){
                var row=new int[tail.Length+1];row[0]=block;
                Array.Copy(tail,0,row,1,tail.Length);result.Add(row);
            }
        }
        return result;
    }
    static void Setup(int m) {
        n=m;full=(1<<n)-1;partitions=new List<int[]>[full+1];
        for(int i=0;i<=full;i++)Parts(i);
        sizes=new int[full+1];types=new int[full+1];live=new int[full+1];
        w=new int[full+1,3];hard=new int[16,3];totals=new int[1000];
        for(int i=1;i<=full;i++)sizes[i]=1+sizes[i&(i-1)];
    }
    static int Weights(int a,int b,int c,int d) {
        int[] xs={a,b,c};int sum=0,max=0,ex=0,ev=0;
        for(int i=0;i<d;i++){int z=Math.Abs(xs[i]);sum+=z;max=Math.Max(max,z);ex+=Math.Max(0,z-1);if((z&1)==0)ev++;}
        if(ev==0)return ex<=2?4:0;
        if(ev!=d)return 0;
        return ((sum<=4)?1:0) | ((max<=2 && sum<=6)?2:0);
    }
    static int GetAllowed(int a,int b,int c,int d) {
        if(Math.Abs(a)>4 || Math.Abs(b)>4 || Math.Abs(c)>4) return 0;
        // Zero coordinates in unused slots are encoded by 9 and can never collide with a live weight.
        return allowed[a+4,d>1?b+4:9,d>2?c+4:9];
    }
    static void Process(string[] fields) {
        string word=fields[0];rank=int.Parse(fields[1]);
        if(n!=word.Length)Setup(word.Length);
        string[] legs=fields[2].Split(',');
        Array.Clear(live,0,live.Length);Array.Clear(totals,0,totals.Length);
        for(int i=0;i<n;i++){
            int bit=1<<i;int code=int.Parse(legs[i]);
            for(int j=0;j<3;j++){w[bit,j]=(code%10)-4;code/=10;}
            if(i<4){
                int hc=int.Parse(fields[3].Split(',')[i]);
                for(int a=0;a<3;a++){hard[bit,a]=(hc%10)-4;hc/=10;}
            }
            live[bit]=1<<"HCS".IndexOf(word[i]);
            if((GetAllowed(w[bit,0],w[bit,1],w[bit,2],rank)&live[bit])==0)throw new Exception("external weight");
        }
        for(int b=1;b<full;b++){
            if(sizes[b]<2 || sizes[b]>n-2)continue;
            int one=b&(-b);for(int j=0;j<3;j++)w[b,j]=w[one,j]+w[b^one,j];
            int only=GetAllowed(w[b,0],w[b,1],w[b,2],rank);
            if(only==0)continue;
            int any=0;
            foreach(int[] row in partitions[b]){
                if(row.Length<2)continue;
                int h=0,c=0,f=0,hc=0;bool bad=false;
                foreach(int v in row){
                    switch(live[v]){
                        case 0:bad=true;break;case 1:h++;break;case 2:c++;break;
                        case 3:hc++;break;case 4:f++;break;default:throw new Exception("parity");
                    }
                    if(bad)break;
                }
                if(bad)continue;
                for(int t=0;t<=hc;t++)any|=root[100*(h+t)+10*(c+hc-t)+f]&only;
                if(any==only)break;
            }
            live[b]=any;
        }
        Measure(word,int.Parse(fields[4]),fields.Length>5);
    }
static readonly Dictionary<ulong,double[]> Fees = new Dictionary<ulong,double[]>();
    static double[][] BaseFee=new double[1000][];
    static int[] Raw=new int[512];static int[,] Tag=new int[512,3];
    static ulong Insert(ulong key,int code){
        ulong low=0,hi=key;int shift=0;
        while(hi!=0 && (int)(hi&127)<code){low|=(hi&127)<<shift;hi>>=7;shift+=7;}
        return low|((ulong)code<<shift)|(hi<<(shift+7));
    }
    static Dictionary<ulong,int> Frequencies=new Dictionary<ulong,int>();
    static void Join(int[] row,int i,ulong key,int hcf){
        for(;i<row.Length;i++){
            int v=row[i],q=live[v];if(q==3){
                Join(row,i+1,Insert(key,Tag[v,0]),hcf+100);
                key=Insert(key,Tag[v,1]);hcf+=10;
            }else{
                int f=q==1?0:q==2?1:2;key=Insert(key,Tag[v,f]);hcf+=f==0?100:f==1?10:1;
            }
        }
        int past;
        if(Frequencies.TryGetValue(key,out past))Frequencies[key]=past+1;
        else{Frequencies.Add(key,1);Histograms[key]=hcf;}
    }
    static Dictionary<ulong,int> Histograms=new Dictionary<ulong,int>();
    static Dictionary<ulong,long> Exposure=new Dictionary<ulong,long>();
    static string ExposurePath=null;
    static bool CanonicalFees=false;
    static ulong FeeKey(ulong code){
        if(!CanonicalFees)return code;
        ulong z=0;int shift=0;
        while(code!=0){int e=(int)(code&127)-1;if(e>=32)e&=~1;z|=(ulong)(e+1)<<shift;code>>=7;shift+=7;}
        return z;
    }
    static void SaveExposure(){
        if(ExposurePath==null)return;
        using(var f=new StreamWriter(ExposurePath))foreach(var p in Exposure)f.WriteLine(p.Key+" "+p.Value);
    }
    static void LoadPrices(string path){
        foreach(string line in File.ReadLines(path)){
            var z=line.Split(' ');var r=new double[12];
            for(int i=0;i<12;i++)r[i]=double.Parse(z[i+2],System.Globalization.CultureInfo.InvariantCulture);
            if(z[0]=="H")BaseFee[int.Parse(z[1])]=r;
            else Fees.Add(ulong.Parse(z[1]),r);
        }
    }
    static void Measure(string word,int id,bool detail){
        Frequencies.Clear();Histograms.Clear();
        for(int v=1;v<full;v++)for(int f=0;f<3;f++)Tag[v,f]=1+32*f+2*(w[v,0]+4)+(sizes[v]>1?1:0);
        foreach(int[] row in partitions[full]){
            if(row.Length<2)continue;bool hit=true;foreach(int v in row)if(live[v]==0){hit=false;break;}
            if(hit)Join(row,0,0,0);
        }
        var cost=new double[12];var miss=new double[12];int placements=0,missing=0;var by=new Dictionary<int,int>();
        var unr=detail?new List<string>():null;
        foreach(var pair in Frequencies){
            double[] pr;int count=pair.Value,h=Histograms[pair.Key];placements+=count;
            if(h>=1000||BaseFee[h]==null)throw new Exception("missing fallback "+h);
            if(!by.ContainsKey(h))by[h]=0;by[h]+=count;
            ulong rateKey=FeeKey(pair.Key);
            if(!Fees.TryGetValue(rateKey,out pr)){
                missing++;pr=BaseFee[h];
                if(ExposurePath!=null){long sum;Exposure.TryGetValue(rateKey,out sum);Exposure[rateKey]=sum+count;}
                for(int i=0;i<12;i++)miss[i]+=count*pr[i];
                if(detail)unr.Add(pair.Key+"="+count);
            }
            for(int i=0;i<12;i++)cost[i]+=pr[i]*count;
        }
        var x=new List<string>();x.Add(id.ToString());x.Add(Frequencies.Count.ToString());x.Add(placements.ToString());x.Add(missing.ToString());
        for(int i=0;i<12;i++)x.Add(cost[i].ToString("R",System.Globalization.CultureInfo.InvariantCulture));
        for(int i=0;i<12;i++)x.Add(miss[i].ToString("R",System.Globalization.CultureInfo.InvariantCulture));
        if(detail){var y=new List<string>();foreach(var p in by)y.Add(p.Key+"="+p.Value);x.Add(String.Join(",",y));x.Add(String.Join(",",unr));}
        Console.WriteLine(String.Join(" ",x));Console.Out.Flush();
    }

    static void Main(string[] args){
        LoadPrices(args[0]); if(args.Length>1 && args[1]!="-")ExposurePath=args[1]; CanonicalFees=args.Length>2;
        for(int a=-4;a<=4;a++)for(int b=-4;b<=4;b++)for(int c=-4;c<=4;c++){
            allowed[a+4,b+4,c+4]=Weights(a,b,c,3);
            allowed[a+4,b+4,9]=Weights(a,b,0,2);allowed[a+4,9,9]=Weights(a,0,0,1);
        }
        for(int i=0;i<10;i++)for(int j=0;j<10-i;j++)for(int k=0;k<10-i-j;k++)root[100*i+10*j+k]=Children(i,j,k);
        for(int i=0;i<10;i++){binomial[i,0]=binomial[i,i]=1;for(int j=1;j<i;j++)binomial[i,j]=binomial[i-1,j]+binomial[i-1,j-1];}
        int index=0;string s;while((s=Console.ReadLine())!=null){if(index++%256==0)Check();Process(s.Split(' '));} SaveExposure();
    }
}
