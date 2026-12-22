using System;
using System.Collections.Generic;
using System.IO;

class Crossing {
    static int n,h,m,max;
    static HashSet<int> wanted;
    static readonly List<int> path=new List<int>();
    static void Controls(){
        foreach(string prefix in new[]{"",".",".."}) foreach(string name in new[]{"STOP","PAUSE"})
            if(File.Exists(Path.Combine(prefix,name))) throw new Exception("worker control file");
    }
    static int[] Beads(int mask) {
        int[] e=new int[h];int j=0;
        for(int i=0;i<=max;i++) if((mask&(1<<i))!=0)e[j++]=i;
        if(j!=h)throw new Exception("bad bead count");
        return e;
    }
    static void Add(Dictionary<int,long> dst,int[] e,int[] f,int[] cap,int loc,int left,int k,long v) {
        if(loc==h){
            if(left!=0)return;
            int mask=0,sg=1;
            for(int i=0;i<h;i++){
                mask|=1<<f[i];
                for(int j=0;j<i;j++)if(f[j]>f[i])sg=-sg;
            }
            long old;dst.TryGetValue(mask,out old);dst[mask]=checked(old+sg*v);
            return;
        }
        for(int j=0;j<=left && e[loc]+k*j<=cap[loc];j++){
            f[loc]=e[loc]+k*j;Add(dst,e,f,cap,loc+1,left-j,k,v);
        }
    }
    static Dictionary<int,long> Multiply(Dictionary<int,long> src,int k) {
        var dst=new Dictionary<int,long>();
        foreach(var item in src){
            if(item.Value==0)continue;
            int[] e=Beads(item.Key),f=new int[h],cap=new int[h];
            for(int i=0;i<h;i++){
                cap[i]=max;
                for(int j=i+1;j<h;j++)if((e[j]-e[i])%k==0){cap[i]=e[j]-k;break;}
            }
            Add(dst,e,f,cap,0,m,k,item.Value);
        }
        return dst;
    }
    static void Visit(Dictionary<int,long> src,int used,int least){
        Controls();
        if(used==n){
            string sig=string.Join("",path.ConvertAll(x=>x.ToString()).ToArray());
            foreach(var kv in src){
                if(kv.Value==0)continue;
                if(wanted!=null){
                    if(wanted.Contains(kv.Key))Console.WriteLine("{0} {1} {2} {3} {4}",n,m,sig,kv.Key,kv.Value);
                    continue;
                }
                int[] e=Beads(kv.Key);int d=e[h-1]-(h-1);
                if(e[h-2]-(h-2)!=d || 2*m>d)continue;
                bool good=true;
                for(int i=0;i<h-2;i++){
                    int mu=e[i]-i+4-m;
                    if(mu<0||mu>8)good=false;
                }
                if(good)Console.WriteLine("{0} {1} {2} {3} {4}",n,m,sig,kv.Key,kv.Value);
            }
            return;
        }
        for(int k=least;k<=n-used;k++){
            if(used+k<n && n-used-k<k)continue;
            path.Add(k);Visit(Multiply(src,k),used+k,k);path.RemoveAt(path.Count-1);
        }
    }
    static void Main(string[] args){
        if(args.Length>0 && args[0]=="gale"){
            var groups=new Dictionary<int,HashSet<int>>();string line;
            while((line=Console.ReadLine())!=null){
                string[] f=line.Split(' ');int k=100*int.Parse(f[0])+int.Parse(f[1]);
                if(!groups.ContainsKey(k))groups[k]=new HashSet<int>();
                groups[k].Add(int.Parse(f[2]));
            }
            foreach(var pair in groups){
                n=pair.Key/100;m=pair.Key%100;wanted=pair.Value;h=n-1;max=0;
                foreach(int key in wanted)for(int i=0;i<30;i++)if((key&(1<<i))!=0)max=Math.Max(max,i);
                Visit(new Dictionary<int,long>{{(1<<h)-1,1}},0,1);
            }
            return;
        }
        for(n=4;n<=9;n++){
            h=n-2;max=h+11;
            for(m=0;m<=6;m++)Visit(new Dictionary<int,long>{{(1<<h)-1,1}},0,1);
        }
    }
}
