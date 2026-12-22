using System;
using System.IO;
using System.Collections.Generic;
using System.Linq;

// Derivatives of symmetrized bracket monomials, including the per-slot Euler reciprocal.
public class B9AffineScalar {
    static int Mod(long q,int p){int z=(int)(q%p);return z<0?z+p:z;}
    public static void Main(string[] args) {
        int p=int.Parse(args[3]);
        using(var words=new BinaryReader(File.OpenRead(args[0])))
        using(var frames=new BinaryReader(File.OpenRead(args[1])))
        using(var output=new BinaryWriter(File.Create(args[2]))){
            int count=words.ReadInt32(),deg=words.ReadInt32(),nq=words.ReadInt32();
            int[] coeff=new int[count];
            byte[] edge=new byte[count*deg],rec=new byte[count*deg*4];
            for(int j=0;j<count;j++){
                coeff[j]=Mod(words.ReadInt32(),p);
                for(int i=0;i<deg;i++)edge[j*deg+i]=words.ReadByte();
                for(int i=0;i<4*deg;i++)rec[4*j*deg+i]=words.ReadByte();
            }
            int n=frames.ReadInt32();output.Write(n);output.Write(nq);
            for(int m=0;m<n;m++){
                int[] d=new int[nq];for(int i=0;i<nq;i++)d[i]=frames.ReadInt32();
                long[] grad=new long[nq],norm=new long[4*nq];long total=0;
                int[] pre=new int[deg+1];
                for(int j=0;j<count;j++){
                    int z=j*deg;pre[0]=coeff[j];
                    for(int i=0;i<deg;i++)pre[i+1]=(int)((long)pre[i]*d[edge[z+i]]%p);
                    total+=pre[deg];int suffix=1;
                    for(int i=deg-1;i>=0;i--){
                        int e=edge[z+i],val=(int)((long)pre[i]*suffix%p);
                        grad[e]+=val;int off=(z+i)*4,tar=e*4;
                        for(int k=0;k<4;k++)norm[tar+k]+=(long)val*rec[off+k];
                        suffix=(int)((long)suffix*d[e]%p);
                    }
                }
                output.Write(Mod(total,p));
                foreach(long q in grad)output.Write(Mod(q,p));
                foreach(long q in norm)output.Write(Mod(q,p));
            }
        }
    }
}
