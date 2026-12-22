using System;
using System.Collections.Generic;
using System.IO;
// Weyl alternants for symplectic character coefficients on products of cyclically permuted SL(2) factors.
class FivePlaneCharacters {
    struct Edge {public int source;public byte degree;public sbyte sign;}
    static int n,size,maxDegree;
    static int[][] shapes;
    static Dictionary<ulong,int> index=new Dictionary<ulong,int>();
    static List<Edge>[][] edges;
    static ulong Key(int[] a){ulong k=0;for(int j=0;j<n;j++)k|=(ulong)a[j]<<(5*j);return k;}
    static void Choices(int target,int step,int[] hi,int[] lo,int[] selected,int depth,int degree,int sign,List<Edge> dest){
        if(depth==n){
            int[] lower=(int[])selected.Clone();Array.Sort(lower);Array.Reverse(lower);
            for(int j=0;j<n;j++)lower[j]-=n-1-j;
            dest.Add(new Edge{source=index[Key(lower)],degree=(byte)degree,sign=(sbyte)sign});return;
        }
        for(int b=hi[depth];b>=lo[depth];b-=step){
            selected[depth]=b;int sg=sign;
            for(int j=0;j<depth;j++)if(selected[j]<b)sg=-sg;
            Choices(target,step,hi,lo,selected,depth+1,degree+(hi[depth]-b)/step,sg,dest);
        }
    }
    static List<Edge>[] Pieri(int k){
        if(edges[k]!=null)return edges[k];
        var adj=new List<Edge>[size];int[] hi=new int[n],lo=new int[n],sel=new int[n];
        for(int i=0;i<size;i++){
            for(int j=0;j<n;j++)hi[j]=shapes[i][j]+n-1-j;
            for(int j=0;j<n;j++){
                lo[j]=hi[j]%k;
                for(int a=j+1;a<n;a++)if(hi[j]%k==hi[a]%k){lo[j]=hi[a]+k;break;}
            }
            adj[i]=new List<Edge>();Choices(i,k,hi,lo,sel,0,0,1,adj[i]);
        }
        edges[k]=adj;return adj;
    }
    static long[] Cycle(long[] input,int k){
        var A=Pieri(k);int md=maxDegree/k;var middle=new long[(md+1)*size];var output=new long[size];
        checked{
            for(int i=0;i<size;i++)foreach(Edge e in A[i])middle[e.degree*size+i]+=e.sign*input[e.source];
            for(int i=0;i<size;i++)foreach(Edge e in A[i]){
                int id=e.degree*size+e.source;long v=middle[id];
                if(e.degree>=2)v-=middle[id-2*size];output[i]+=e.sign*v;
            }
        }
        return output;
    }
    static long[] Numerator(){
        var a=new long[size];
        for(int i=0;i<size;i++){
            int[] x=shapes[i];int sum=0;bool ok=true;
            for(int j=0;j<n;j++){
                sum+=x[j];if(x[j]<=j)continue;
                int col=0;for(int t=0;t<n;t++)if(x[t]>j)col++;
                if(col-j-1!=x[j]-j){ok=false;break;}
            }
            if(ok)a[i]=sum%4==0?1:-1;
        }
        return a;
    }
    static int Main(){
        var rd=new BinaryReader(Console.OpenStandardInput());var wr=new BinaryWriter(Console.OpenStandardOutput());
        n=rd.ReadInt32();size=rd.ReadInt32();shapes=new int[size][];edges=new List<Edge>[n+1][];
        for(int i=0;i<size;i++){
            shapes[i]=new int[n];int d=0;for(int j=0;j<n;j++){shapes[i][j]=rd.ReadInt32();d+=shapes[i][j];}
            index.Add(Key(shapes[i]),i);maxDegree=Math.Max(maxDegree,d);
        }
        int count=rd.ReadInt32();var cache=new Dictionary<string,long[]>();cache[""]=Numerator();wr.Write(count);
        for(int c=0;c<count;c++){
            int r=rd.ReadInt32();string key="";long[] value=cache[key];
            for(int j=0;j<r;j++){
                int k=rd.ReadInt32();key+=","+k;long[] after;
                if(!cache.TryGetValue(key,out after)){after=Cycle(value,k);cache[key]=after;}
                value=after;
            }
            for(int i=0;i<size;i++)wr.Write(value[i]);
        }
        wr.Flush();return 0;
    }
}
