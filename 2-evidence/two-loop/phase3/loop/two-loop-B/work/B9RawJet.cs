using System;
using System.IO;
using System.Collections.Generic;
using System.Linq;

// Symmetrized one-height two-forms. Each output row is a whole conserved null-row fibre.
public class B9RawJet {
    const int P=1009;
    static int m,words,dots;
    static List<int[]> perms=new List<int[]>();
    static void Perm(int[] a,int j,int used) {
        if(j==m){ perms.Add((int[])a.Clone()); return; }
        for(int z=0;z<m;z++)if((used&(1<<z))==0){a[j]=z;Perm(a,j+1,used|(1<<z));}
    }
    static int Key(int[] p,int[] a) {
        int code=0;
        for(int j=0;j<a.Length;j++) code=code*m+p[a[j]];
        return code;
    }
    static int[] ReadInts(BinaryReader r,int n) {
        int[] a=new int[n];for(int i=0;i<n;i++)a[i]=r.ReadInt32();return a;
    }
    static int Res(long z){return (int)((z%P+P)%P);}
    static void Main(string[] args) {
        int[][] G=File.ReadLines(args[1]).Select(x=>x.Split(' ').Select(int.Parse).ToArray()).ToArray();
        using(var input=new BinaryReader(File.OpenRead(args[0])))
        using(var output=new BinaryWriter(File.Create(args[2]))) {
            m=input.ReadInt32();int n=input.ReadInt32(),edgeCount=input.ReadInt32();
            int[] d4=ReadInts(input,(int)Math.Pow(m,4)),d5=ReadInts(input,(int)Math.Pow(m,5));
            int[][] X=new int[m*m][];for(int j=0;j<m*m;j++)X[j]=ReadInts(input,n);
            int[][] edges=new int[edgeCount][];for(int j=0;j<edgeCount;j++)edges[j]=ReadInts(input,4);
            Perm(new int[m],0,0);int N=perms.Count;
            short[][] mats=new short[edgeCount][];
            for(int j=0;j<edgeCount;j++){
                mats[j]=new short[N];int[] e=edges[j];
                for(int i=0;i<N;i++)mats[j][i]=(short)d4[Key(perms[i],e)];
            }
            var five=new short[N];var dot=new byte[m*m][];var e5=new int[]{0,1,2,3,4};
            for(int i=0;i<N;i++)five[i]=(short)d5[Key(perms[i],e5)];
            for(int j=0;j<m;j++)for(int k=0;k<m;k++){
                byte[] v=dot[m*j+k]=new byte[N];
                for(int i=0;i<N;i++)v[i]=(byte)(m*perms[i][j]+perms[i][k]);
            }
            words=G[0].Length-4;dots=m*m;
            var A=new long[dots*dots];
            var AX=new int[dots*n];
            output.Write(G.Length);output.Write(n*(n-1)/2);
            foreach(var g in G) {
                Array.Clear(A,0,A.Length);Array.Clear(AX,0,AX.Length);
                byte[] left=dot[m*g[words]+g[words+1]],right=dot[m*g[words+2]+g[words+3]];
                if(words==4){
                    short[] a=mats[g[0]],b=mats[g[1]],c=mats[g[2]],d=mats[g[3]];
                    // At least three distinct marked dot labels: <=(m-3)! terms per bin. With
                    // exactly two (opposite edges) the bound is (m-2)! * 504^5 < 2^63 too.
                    for(int i=0;i<N;i++)A[dots*left[i]+right[i]]+=(long)five[i]*a[i]*b[i]*c[i]*d[i];
                }else if(words==2){
                    short[] a=mats[g[0]],b=mats[g[1]];
                    for(int i=0;i<N;i++)A[dots*left[i]+right[i]]+=(long)five[i]*a[i]*b[i];
                }else throw new ArgumentException("Unsupported bracket count");
                for(int w=0;w<dots;w++)for(int z=0;z<dots;z++){
                    int v=Res(A[w*dots+z]-A[z*dots+w]);if(v==0)continue;
                    for(int j=0;j<n;j++)AX[w*n+j]+=v*X[z][j];
                }
                for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
                    long v=0;for(int w=0;w<dots;w++)v+=(long)X[w][i]*(AX[w*n+j]%P);
                    output.Write((UInt16)Res(v));
                }
            }
        }
    }
}
