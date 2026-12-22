using System;
using System.IO;
using System.Collections.Generic;
using System.Linq;
using System.Diagnostics;
using System.Threading.Tasks;

public class A0012OrbitUpper {
    sealed class Frame {
        public int[][] h=new int[8][],a=new int[8][];
        public int[,] nn=new int[8,8],cm=new int[8,8];
        public Frame(BinaryReader r){
            for(int i=0;i<8;i++){
                h[i]=new int[4];a[i]=new int[4];
                for(int j=0;j<4;j++)h[i][j]=r.ReadInt32();
                for(int j=0;j<4;j++)a[i][j]=r.ReadInt32();
            }
            for(int i=0;i<8;i++)for(int j=i+1;j<8;j++){
                nn[i,j]=r.ReadInt32();int x=r.ReadInt32()+r.ReadInt32();
                if(x%8!=0)throw new Exception("charged trace is not integral");cm[i,j]=x/8;
            }
        }
    }
    static int[][] graphs; static int[] ids; static int groups;
    static List<int[]> perms=new List<int[]>();
    static void Permute(int[] p,int k,int used){
        if(k==6){perms.Add((int[])p.Clone());return;}
        for(int i=0;i<6;i++)if((used&(1<<i))==0){p[k]=i;Permute(p,k+1,used|(1<<i));}
    }
    static int Minor(int[] u,int[] v,int[] w,int[] z){
        int s=0;
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
            int k=0;while(k==i||k==j)k++;
            int l=6-i-j-k;
            s+=(((i+j)%2==1)?1:-1)*(u[i]*v[j]-u[j]*v[i])*(w[k]*z[l]-w[l]*z[k]);
        }
        return s;
    }
    static long[][] Row(Frame f) {
        checked {
            var ans=Enumerable.Range(0,groups).Select(u=>new long[graphs.Length]).ToArray(); int pos=0;
            var t=new int[8,8,8];
            for(int i=0;i<8;i++)for(int j=0;j<8;j++)for(int k=j+1;k<8;k++){
                int s=Minor(f.h[i],f.a[i],f.h[j],f.h[k]);t[i,j,k]=s;t[i,k,j]=-s;
            }
            int[] a=new int[294],b=new int[294],c=new int[294];
            for(int p=0;p<8;p++)for(int q=p+1;q<8;q++){
                int nx=ids[pos++],ny=ids[pos++],nz=ids[pos++]; int nn=f.nn[p,q],cm=f.cm[p,q];if(nn==0 && cm==0)continue;
                var rest=Enumerable.Range(0,8).Where(i=>i!=p&&i!=q).ToArray();
                foreach(var perm in perms){
                    int[] v=new int[6];for(int i=0;i<6;i++)v[i]=rest[perm[i]];
                    int index=0;
                    for(int i=0;i<6;i++)for(int j=0;j<7;j++)for(int k=0;k<7;k++,index++){
                        if(j==k){a[index]=b[index]=c[index]=0;continue;}
                        if(j<6 && k<6){a[index]=b[index]=c[index]=t[v[i],v[j],v[k]];continue;}
                        int x=j==6?t[v[i],p,v[k]]:t[v[i],v[j],p];
                        int y=j==6?t[v[i],q,v[k]]:t[v[i],v[j],q];
                        a[index]=x+y;b[index]=x;c[index]=y;
                    }
                    for(int g=0;g<graphs.Length;g++){
                        var word=graphs[g];long x=1,y=1,z=1;
                        for(int i=0;i<6;i++){
                            int j=word[i];x*=a[j];y*=b[j];z*=c[j];
                            if((x|y|z)==0)break;
                        }
                        ans[nx][g]+=x*nn;ans[ny][g]-=y*cm;ans[nz][g]-=z*cm;
                    }
                }
            }
            return ans;
        }
    }
    public static void Main(string[] args){
        using(var ix=new BinaryReader(File.OpenRead(args[4]))){groups=ix.ReadInt32();ids=Enumerable.Range(0,84).Select(a=>ix.ReadInt32()).ToArray();} Permute(new int[6],0,0);
        graphs=File.ReadAllLines(args[0]).Select(l=>l.Split(' ').Select(int.Parse).ToArray()).Select(g=>Enumerable.Range(0,6).Select(i=>49*i+7*g[2*i]+g[2*i+1]).ToArray()).ToArray();
        var timer=Stopwatch.StartNew();
        using(var r=new BinaryReader(File.OpenRead(args[1])))
        using(var w=new BinaryWriter(File.Create(args[2]))){
            int n=r.ReadInt32();int limit=int.Parse(args[3]);if(limit>0)n=Math.Min(limit,n);
            w.Write(n);w.Write(graphs.Length);
            var rows=new Frame[n];for(int i=0;i<n;i++)rows[i]=new Frame(r);
            for(int start=0;start<n;start+=12){
                var batch=new long[Math.Min(12,n-start)][][];
                Parallel.For(0,batch.Length,new ParallelOptions{MaxDegreeOfParallelism=1},i=>batch[i]=Row(rows[start+i]));
                foreach(var y in batch)foreach(var t in y)foreach(long s in t)w.Write(s);
                if(start%60==0)Console.WriteLine((start+batch.Length)+" of "+n+" rows; "+timer.Elapsed.TotalSeconds.ToString("F1")+" seconds");
            }
            Console.WriteLine("complete "+n+" rows; "+timer.Elapsed.TotalSeconds.ToString("F1")+" seconds");
        }
    }
}
