using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;

// Full S10 Reynolds orbit, sparse exterior factors on their own leg, then restriction to sum x=0.
// C# 5 syntax for the installed desktop compiler. Determinant products accumulate before reduction.
class B9TenRaw {
    const int P=1009, n=10, N=362880, nr=30, nf=26, full=4060, size=2600;
    static byte[] perm=new byte[N*n]; static int pos;
    static int[] fact={1,1,2,6,24,120,720,5040,40320,362880,3628800};
    static int Mod(long a){int b=(int)(a%P);return b<0?b+P:b;}
    static int Center(int a){a=Mod(a);return a>P/2?a-P:a;}
    static void Perm(int[] v,int depth,int mask) {
        if(depth==10){for(int i=0;i<n;i++)perm[pos++]=(byte)v[i];return;}
        for(int j=0;j<n;j++)if((mask&(1<<j))==0){v[depth]=j;Perm(v,depth+1,mask|(1<<j));}
    }
    static void Indices(List<int[]> outv,List<int> cur,int first,int count,int limit){
        if(count==0){outv.Add(cur.ToArray());return;}
        for(int i=first;i<=limit-count;i++){cur.Add(i);Indices(outv,cur,i+1,count-1,limit);cur.RemoveAt(cur.Count-1);}
    }
    static List<int[]> Edges(int deg,int lim){var o=new List<int[]>();Indices(o,new List<int>(),0,deg,lim);return o;}
    static short[] Det(int[] e,int[] table){
        var a=new short[N];int x=e[0],y=e[1],z=e[2],t=e[3];
        if(e.Length==4)for(int j=0,i=0;j<N;j++,i+=n)a[j]=(short)table[1000*perm[i+x]+100*perm[i+y]+10*perm[i+z]+perm[i+t]];
        else {int u=e[4];for(int j=0,i=0;j<N;j++,i+=n)a[j]=(short)table[10000*perm[i+x]+1000*perm[i+y]+100*perm[i+z]+10*perm[i+t]+perm[i+u]];}
        return a;
    }
    static int[] Read(BinaryReader f,int k){var a=new int[k];for(int i=0;i<k;i++)a[i]=f.ReadInt32();return a;}
    static int Triple(int a,int b,int c,int dim){return (a*dim+b)*dim+c;}
    static int[] Anti(int dim){
        var idx=new int[dim*dim*dim];int k=0;
        for(int a=0;a<dim;a++)for(int b=a+1;b<dim;b++)for(int c=b+1;c<dim;c++){
            k++;idx[Triple(a,b,c,dim)]=idx[Triple(b,c,a,dim)]=idx[Triple(c,a,b,dim)]=k;
            idx[Triple(c,b,a,dim)]=idx[Triple(a,c,b,dim)]=idx[Triple(b,a,c,dim)]=-k;
        }
        return idx;
    }
    // Each column of the transposed exterior-cube restriction, in sparse signed residues.
    static Tuple<int[],short[]>[] Restriction(int[] K){
        var tr=Anti(nf);var output=new List<Tuple<int[],short[]>>();
        foreach(var q in Edges(3,nr)){
            var s=new long[size];
            for(int i=0;i<nf;i++){int a=K[nf*q[0]+i];if(a==0)continue;
            for(int j=0;j<nf;j++){int b=K[nf*q[1]+j];if(b==0)continue;
            for(int k=0;k<nf;k++){int c=K[nf*q[2]+k],ix=tr[Triple(i,j,k,nf)];if(c!=0 && ix!=0)s[Math.Abs(ix)-1]+=(long)Math.Sign(ix)*a*b*c;}}}
            var ids=new List<int>();var val=new List<short>();
            for(int i=0;i<size;i++){int v=Center(Mod(s[i]));if(v!=0){ids.Add(i);val.Add((short)v);}}
            output.Add(Tuple.Create(ids.ToArray(),val.ToArray()));
        }
        return output.ToArray();
    }
    static unsafe void Accum(int[] g,short[][] D,short[][] H,int[] X,short[] pair,long[] T){
        int k=g[0],step=fact[10-k],d1=g[6],d2=g[7],d3=g[8],d4=g[9],d5=g[10],d6=g[11];
        fixed(short* f=H[g[1]], a=D[g[2]], b=D[g[3]], c=D[g[4]], d=D[g[5]], pp=pair)
        fixed(byte* p=perm)fixed(int* x=X)fixed(long* tensor=T){
            for(int i=0;i<N;){
                int start=i,end=i+step;long sum=0;
                for(;i<end;i++)sum+=(long)f[i]*a[i]*b[i]*c[i]*d[i];
                int w=Center(Mod(sum));if(w==0)continue;
                byte* t=p+10*start;int ix=t[d1]*10+t[d2],iy=t[d3]*10+t[d4],iz=t[d5]*10+t[d6];
                short* uv=pp+9*(100*iy+iz);int yy=3*t[d3],zz=3*t[d5];
                for(int l=0;l<3;l++){
                    int t0=w*x[3*ix+l];if(t0==0)continue;long* res=tensor+nr*nr*l+yy*nr+zz;
                    res[0]+=t0*uv[0];res[1]+=t0*uv[1];res[2]+=t0*uv[2];
                    res[nr]+=t0*uv[3];res[nr+1]+=t0*uv[4];res[nr+2]+=t0*uv[5];
                    res[2*nr]+=t0*uv[6];res[2*nr+1]+=t0*uv[7];res[2*nr+2]+=t0*uv[8];
                }
            }
        }
    }
    static void Main(string[] args){
        var graphs=File.ReadLines(args[1]).Select(s=>s.Split(' ').Select(int.Parse).ToArray()).ToArray();
        int[] t4,t5,X,K;
        using(var f=new BinaryReader(File.OpenRead(args[0]))){t4=Read(f,10000);t5=Read(f,100000);X=Read(f,300);K=Read(f,nr*nf);}
        var pair=new short[90000];
        for(int a=0;a<100;a++)for(int b=0;b<100;b++)for(int i=0;i<3;i++)for(int j=0;j<3;j++)
            pair[9*(a*100+b)+3*i+j]=(short)Center(X[3*a+i]*X[3*b+j]);
        var e4=Edges(4,10);var e5=Edges(5,10);var active4=graphs.SelectMany(g=>g.Skip(2).Take(4)).Distinct().ToArray();
        var active5=graphs.Select(g=>g[1]).Distinct().ToArray();
        var A=Anti(nr);var vals=new ushort[graphs.Length][];for(int j=0;j<graphs.Length;j++)vals[j]=new ushort[full];
        var ts=Stopwatch.StartNew();
        for(int first=0;first<n;first++){
            int[] order=new int[n];order[0]=first;pos=0;Perm(order,1,1<<first);if(pos!=N*n)throw new Exception("perm");
            var det4=new short[e4.Count][];var det5=new short[e5.Count][];
            foreach(int j in active4)det4[j]=Det(e4[j],t4);foreach(int j in active5)det5[j]=Det(e5[j],t5);
            var T=new long[3*nr*nr];var map=new int[T.Length];var W=new long[full];
            for(int i=0;i<T.Length;i++)map[i]=A[first*3*nr*nr+i];
            for(int j=0;j<graphs.Length;j++){
                Array.Clear(T,0,T.Length);Array.Clear(W,0,W.Length);
                var g=graphs[j];if(g[6]!=0)throw new Exception("first dot must be rooted at zero");
                Accum(g,det4,det5,X,pair,T);
                for(int u=0;u<map.Length;u++){int z=map[u];if(z>0)W[z-1]+=T[u];else if(z<0)W[-z-1]-=T[u];}
                for(int i=0;i<full;i++)if(W[i]!=0)vals[j][i]=(ushort)Mod(vals[j][i]+W[i]);
            }
            Console.WriteLine("shard "+first+" graphs "+graphs.Length+" seconds "+(ts.ElapsedMilliseconds/1000.0));
        }
        var R=Restriction(K);using(var outp=new BinaryWriter(File.Create(args[2]))){
            outp.Write(graphs.Length);outp.Write(size);
            foreach(var val in vals){var v=new long[size];for(int i=0;i<full;i++)if(val[i]!=0){
                int x=val[i];var row=R[i];int[] ix=row.Item1;short[] q=row.Item2;
                for(int j=0;j<ix.Length;j++)v[ix[j]]+=(long)x*q[j];}
                for(int k=0;k<size;k++)outp.Write((ushort)Mod(v[k]));
            }
        }
    }
}

