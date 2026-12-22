using System;
using System.Collections.Generic;
using System.IO;
using System.Text;

class WeylTrees {
    static List<int[]>[] partitions;
    static readonly int[] bound={4,2,3};
    static int[] sizes,query,which;
    static int[] root=new int[1000];
    static int n,full,cap;
    static void Check(){
        foreach(string pre in new[]{"",".."})foreach(string f in new[]{"STOP","PAUSE"})
            if(File.Exists(Path.Combine(pre,f)))throw new Exception("control file");
    }
    static List<int[]> Parts(int set){
        if(partitions[set]!=null)return partitions[set];
        var ret=new List<int[]>();partitions[set]=ret;
        if(set==0){ret.Add(new int[0]);return ret;}
        int bit=set&(-set);
        for(int block=set;block>0;block=(block-1)&set){
            if((block&bit)==0)continue;
            foreach(int[] row in Parts(set^block)){
                var q=new int[row.Length+1];q[0]=block;Array.Copy(row,0,q,1,row.Length);ret.Add(q);
            }
        }
        return ret;
    }
    static int Parent(int h,int c,int s){
        if(c+s==0 && h>=3)return 1;
        if(c==2 && s==0 && h>=1)return 1;
        if(c==3 && s==0 && h==0)return 1;
        if(c==0 && s==2 && h>=1)return 1;
        if(c==1 && s==2)return 1;
        if(c==0 && s==4)return 1;
        return 0;
    }
    static int RootMask(int h,int c,int s){
        return Parent(h+1,c,s)+2*Parent(h,c+1,s)+4*Parent(h,c,s+1);
    }
    static int Roots(int[] parts,int j,int h,int c,int s){
        if(j==parts.Length)return root[100*h+10*c+s];
        int v=which[parts[j]],r=0;
        if((v&1)!=0)r|=Roots(parts,j+1,h+1,c,s);
        if((v&2)!=0)r|=Roots(parts,j+1,h,c+1,s);
        if((v&4)!=0)r|=Roots(parts,j+1,h,c,s+1);
        return r;
    }
    static void Reads(int[] parts,int j,int h,int c,int s){
        if(j==parts.Length){query[100*h+10*c+s]++;return;}
        int v=which[parts[j]];
        if((v&1)!=0)Reads(parts,j+1,h+1,c,s);
        if((v&2)!=0)Reads(parts,j+1,h,c+1,s);
        if((v&4)!=0)Reads(parts,j+1,h,c,s+1);
    }
    static void Setup(int a){
        n=a;full=(1<<n)-1;cap=n-2;
        partitions=new List<int[]>[full+1];Parts(full);
        sizes=new int[full+1];
        for(int m=1;m<=full;m++)sizes[m]=sizes[m&(m-1)]+1;
    }
    static void Main(){
        for(int i=0;i<10;i++)for(int j=0;j<10-i;j++)for(int k=0;k<10-i-j;k++)
            root[100*i+10*j+k]=RootMask(i,j,k);
        string line;int index=0;
        while((line=Console.ReadLine())!=null){
            if(index++%20==0)Check();
            string[] bits=line.Split(' ');string word=bits[0];if(n!=word.Length)Setup(word.Length);
            int[] q=Array.ConvertAll(bits[1].Split(','),int.Parse);
            int[] alt=Array.ConvertAll(bits[2].Split(','),int.Parse);
            int[] alt2=Array.ConvertAll(bits[3].Split(','),int.Parse);
            int[] tangent2=new int[full+1];int[] tangent=new int[full+1];int[] mass=new int[full+1];which=new int[full+1];query=new int[1000];
            for(int i=0;i<n;i++){tangent2[1<<i]=alt2[i];tangent[1<<i]=alt[i];mass[1<<i]=q[i];which[1<<i]=1<<"HCS".IndexOf(word[i]);}
            for(int b=2;b<full;b++){
                int k=sizes[b];if(k<2||k>cap)continue;
                int i=b&(-b);mass[b]=mass[i]+mass[b^i];tangent[b]=tangent[i]+tangent[b^i];tangent2[b]=tangent2[i]+tangent2[b^i];
                int only=0;for(int t=0;t<3;t++)if(Math.Abs(mass[b])<=bound[t] && Math.Abs(tangent[b])<=bound[t] && Math.Abs(tangent2[b])<=bound[t] && Math.Abs(mass[b])+Math.Abs(tangent[b])+Math.Abs(tangent2[b])<=(t==0?4:t==1?6:5) && (tangent2[b]&1)==(t==2?1:0) && (mass[b]&1)==(t==2?1:0) && (tangent[b]&1)==(t==2?1:0))only|=1<<t;
                if(only==0)continue;
                int found=0;
                foreach(int[] a in Parts(b)){
                    if(a.Length==1)continue;
                    found|=Roots(a,0,0,0,0)&only;
                    if(found==only)break;
                }
                which[b]=found;
            }
            foreach(int[] a in Parts(full))if(a.Length>=2)Reads(a,0,0,0,0);
            var row=new StringBuilder();
            for(int i=0;i<1000;i++)if(query[i]!=0)row.Append(" "+i+","+query[i]);
            Console.WriteLine(word+" "+bits[1]+" "+bits[2]+" "+bits[3]+row.ToString());
        }
    }
}

