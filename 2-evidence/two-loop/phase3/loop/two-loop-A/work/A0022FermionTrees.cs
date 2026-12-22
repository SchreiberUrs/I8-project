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
            if(b<16){
                for(int j=0;j<3;j++)hard[b,j]=hard[one,j]+hard[b^one,j];
                only&=GetAllowed(hard[b,0],hard[b,1],hard[b,2],3);
            }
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
        foreach(int[] row in partitions[full]){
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
            for(int t=0;t<=hc;t++)totals[100*(h+t)+10*(c+hc-t)+f]+=binomial[hc,t];
        }
        var output=new StringBuilder();
        for(int i=0;i<1000;i++)if(totals[i]>0)output.Append(i+"="+totals[i]+" ");
        Console.WriteLine(output.ToString());
    }
    static void Main(){
        for(int a=-4;a<=4;a++)for(int b=-4;b<=4;b++)for(int c=-4;c<=4;c++){
            allowed[a+4,b+4,c+4]=Weights(a,b,c,3);
            allowed[a+4,b+4,9]=Weights(a,b,0,2);allowed[a+4,9,9]=Weights(a,0,0,1);
        }
        for(int i=0;i<10;i++)for(int j=0;j<10-i;j++)for(int k=0;k<10-i-j;k++)root[100*i+10*j+k]=Children(i,j,k);
        for(int i=0;i<10;i++){binomial[i,0]=binomial[i,i]=1;for(int j=1;j<i;j++)binomial[i,j]=binomial[i-1,j]+binomial[i-1,j-1];}
        int index=0;string s;while((s=Console.ReadLine())!=null){if(index++%256==0)Check();Process(s.Split(' '));}
    }
}
