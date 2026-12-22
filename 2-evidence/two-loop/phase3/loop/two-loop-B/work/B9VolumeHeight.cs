using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;
using System.Diagnostics;

// Integrate the six hard exterior parameters by a signed 3+3 minor, leaving the full two-form.
public class B9VolumeHeight {
    const int M=9,P=1009,E=81,T=7140;
    static readonly List<byte[]> perms=new List<byte[]>();
    static readonly byte[][] move=new byte[E][];
    static int[] tris=new int[E*E*E];
    static short[] compound;
    static int[][] X;
    static readonly Dictionary<int,short[]> saved=new Dictionary<int,short[]>();
    static readonly Queue<int> fifo=new Queue<int>();
    static int N,n;
    static int Res(long z){return (int)((z%P+P)%P);}
    static void Perm(byte[] p,int j,int used){
        if(j==M){perms.Add((byte[])p.Clone());return;}
        for(byte i=0;i<M;i++)if((used&(1<<i))==0){p[j]=i;Perm(p,j+1,used|(1<<i));}
    }
    static int[] Ints(BinaryReader f,int k){
        var a=new int[k];Buffer.BlockCopy(f.ReadBytes(k*4),0,a,0,k*4);return a;
    }
    static short[] Triple(int a,int b,int c){
        int key=(a*E+b)*E+c;short[] outp;
        if(saved.TryGetValue(key,out outp))return outp;
        byte[] u=move[a],v=move[b],w=move[c];outp=new short[N];
        for(int i=0;i<N;i++)outp[i]=(short)tris[(u[i]*E+v[i])*E+w[i]];
        if(saved.Count>=120){int old=fifo.Dequeue();saved.Remove(old);}
        saved[key]=outp;fifo.Enqueue(key);return outp;
    }
    static void Prepare(){
        Perm(new byte[M],0,0);N=perms.Count;
        int[] eid=new int[E];int[] xe=new int[36],ye=new int[36];int s=0;
        for(int a=0;a<M;a++)for(int b=a+1;b<M;b++){xe[s]=a;ye[s]=b;eid[M*a+b]=++s;eid[M*b+a]=-s;}
        for(int i=0;i<M;i++)for(int j=0;j<M;j++){
            byte[] rr=move[M*i+j]=new byte[N];
            for(int k=0;k<N;k++)rr[k]=(byte)(M*perms[k][i]+perms[k][j]);
        }
        s=0;int[] order=new int[36*36*36];
        for(int i=0;i<36;i++)for(int j=i+1;j<36;j++)for(int k=j+1;k<36;k++){
            ++s;order[(i*36+j)*36+k]=order[(j*36+k)*36+i]=order[(k*36+i)*36+j]=s;
            order[(j*36+i)*36+k]=order[(i*36+k)*36+j]=order[(k*36+j)*36+i]=-s;
        }
        if(s!=T)throw new Exception("compound dimension");
        for(int a=0;a<E;a++)for(int b=0;b<E;b++)for(int c=0;c<E;c++){
            int i=eid[a],j=eid[b],k=eid[c];if(i*j*k==0)continue;
            int id=order[((Math.Abs(i)-1)*36+Math.Abs(j)-1)*36+Math.Abs(k)-1];
            tris[(a*E+b)*E+c]=((i<0)^(j<0)^(k<0))?-id:id;
        }
    }
    static void Accumulate(int[] e,int[] coeff,long[] aggregate){
        int[] rem=new int[6];
        for(int a=0;a<8;a++)for(int b=a+1;b<8;b++){
            for(int j=0,r=0;j<8;j++)if(j!=a&&j!=b)rem[r++]=e[j];
            // Equal bare Pluecker vectors, including opposite directed edges, have zero determinant.
            bool repeated=false;
            for(int j=0;j<6;j++)for(int k=j+1;k<6;k++)
                if(rem[k]==rem[j]||(rem[k]/9==rem[j]%9&&rem[k]%9==rem[j]/9))repeated=true;
            if(repeated||e[a]==e[b])continue;
            short[] u=Triple(rem[0],rem[1],rem[2]),v=Triple(rem[3],rem[4],rem[5]);
            byte[] l=move[e[a]],r1=move[e[b]];
            int sign=((a+b)%2==1)?1:-1;
            for(int i=0;i<N;i++){
                int x=u[i],y=v[i];
                if(x==0||y==0||coeff[i]==0)continue;
                int val=compound[(Math.Abs(x)-1)*T+Math.Abs(y)-1];
                if((x<0)^(y<0))val=-val;
                aggregate[E*l[i]+r1[i]]+=(long)coeff[i]*val*sign;
            }
        }
    }
    static int[] FourFive(int[] d4,int[] d5,int[] labels){
        var c=new int[N];
        for(int j=0;j<N;j++){
            var p=perms[j];
            int u=(((p[labels[1]]*9+p[labels[2]])*9+p[labels[3]])*9+p[labels[4]]);
            int v=((((p[0]*9+p[1])*9+p[2])*9+p[3])*9+p[4]);
            c[j]=d4[u]*d5[v];
        }
        return c;
    }
    static void Eval(int[] g,int[] coeff,BinaryWriter output){
        int pairs=g[0],nv=8-2*pairs,start=5+2*nv;int[] ed=new int[8];
        var A=new long[E*E];
        for(int i=0;i<nv;i++)ed[i]=M*g[5+2*i]+g[6+2*i];
        for(int bit=0;bit<(1<<pairs);bit++){
            for(int j=0;j<pairs;j++){
                int i=g[start+3*j],k=g[start+3*j+1],h=g[start+3*j+2];
                if((bit&(1<<j))!=0){int tmp=i;i=k;k=tmp;}
                ed[nv+2*j]=M*i+k;ed[nv+2*j+1]=M*i+h;
            }
            Accumulate(ed,coeff,A);
        }
        var AX=new int[E*n];
        for(int i=0;i<E;i++)for(int j=0;j<E;j++){
            int d=Res(A[E*i+j]-A[E*j+i]);if(d==0)continue;
            for(int k=0;k<n;k++)AX[i*n+k]+=d*X[j][k];
        }
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            long z=0;for(int k=0;k<E;k++)z+=(long)X[k][i]*(AX[k*n+j]%P);
            output.Write((ushort)Res(z));
        }
    }
    static void Main(string[] args){
        var G=File.ReadLines(args[1]).Select(l=>l.Split(' ').Select(int.Parse).ToArray()).ToArray();
        using(var f=new BinaryReader(File.OpenRead(args[0])))
        using(var o=new BinaryWriter(File.Create(args[2]))){
            if(f.ReadInt32()!=9)throw new Exception("arity");n=f.ReadInt32();int cnt=f.ReadInt32();
            int[] d4=Ints(f,6561),d5=Ints(f,59049);X=new int[E][];
            for(int i=0;i<E;i++)X[i]=Ints(f,n);
            Ints(f,cnt*4);
            compound=new short[T*T];Buffer.BlockCopy(f.ReadBytes(2*T*T),0,compound,0,2*T*T);
            if(f.BaseStream.Position!=f.BaseStream.Length)throw new Exception("input length");
            Prepare();o.Write(G.Length);o.Write(n*(n-1)/2);
            var watch=Stopwatch.StartNew();var cf=new Dictionary<int,int[]>();
            for(int j=0;j<G.Length;j++){
                var g=G[j];int key=((g[1]*9+g[2])*9+g[3])*9+g[4];int[] c;
                if(!cf.TryGetValue(key,out c)){if(cf.Count>=12)cf.Clear();cf[key]=c=FourFive(d4,d5,g);}
                Eval(g,c,o);
                if((j+1)%25==0){o.Flush();Console.WriteLine("words "+(j+1)+" seconds "+watch.Elapsed.TotalSeconds.ToString("0.0"));}
            }
        }
    }
}

