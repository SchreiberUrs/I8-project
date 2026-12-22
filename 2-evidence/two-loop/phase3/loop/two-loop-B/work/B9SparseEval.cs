using System;
using System.IO;
class B9SparseEval {
    static void Main(string[] a){
        using(var f=new BinaryReader(File.OpenRead(a[0])))using(var g=new BinaryWriter(File.Create(a[1]))){
            int n=f.ReadInt32(),k=f.ReadInt32(),m=f.ReadInt32();
            var val=new ushort[n*k];Buffer.BlockCopy(f.ReadBytes(2*n*k),0,val,0,2*n*k);
            var col=new int[m][];var weight=new int[m][];
            for(int i=0;i<m;i++){int s=f.ReadInt32();col[i]=new int[s];weight[i]=new int[s];for(int j=0;j<s;j++){col[i][j]=f.ReadInt32();weight[i][j]=f.ReadInt32();}}
            for(int i=0;i<n;i++)for(int j=0;j<m;j++){
                int v=0;var c=col[j];var w=weight[j];
                for(int l=0;l<c.Length;l++)v+=val[i*k+c[l]]*w[l];
                v%=1009;g.Write((ushort)(v<0?v+1009:v));
            }
        }
    }
}

