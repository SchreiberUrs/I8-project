using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using E=B21Mixed.Entry;
using M=B21Mixed.Mat;

// Full momentum polynomial of the densitized Einstein-Euler Hessian on the seven-mark exact background.
internal static class B21Boson
{
    static readonly int[] K={2,-1,1,3,2,1,2,1,-1,3,1},Dual={5,6,7,8,9,0,1,2,3,4,10};
    static int[][] Ax=new int[66][],Tri=new int[165][];
    static int[,] H=new int[11,11];
    static readonly int[][] Perm={new[]{0,1,2,1},new[]{0,2,1,-1},new[]{1,0,2,-1},new[]{1,2,0,1},new[]{2,0,1,1},new[]{2,1,0,-1}};
    internal sealed class Conn {
        internal BigInteger Den;
        internal BigInteger[,,] Gamma=new BigInteger[11,11,11];
        internal E[][][] Act=new E[11][][];
        internal int Count;
    }
    internal static Conn Build(M g){
        var c=new Conn();c.Den=g.Den;c.Count=g.Count;
        for(int r=0;r<11;r++)foreach(var t in g.Rows[r])c.Gamma[r,t.Col/11,t.Col%11]=t.Value;
        for(int a=0;a<11;a++){
            c.Act[a]=new E[66][];
            for(int q=0;q<66;q++){
                int i=Ax[q][0],j=Ax[q][1];var v=new BigInteger[66];
                for(int r=0;r<11;r++){v[H[r,j]]+=c.Gamma[r,a,i];v[H[i,r]]+=c.Gamma[r,a,j];}
                var ls=new List<E>();for(int p=0;p<66;p++)if(!v[p].IsZero)ls.Add(new E(p,v[p]));c.Act[a][q]=ls.ToArray();
            }
        }
        return c;
    }
    internal static M[] Principal(M G){
        var raw=new BigInteger[66][];for(int i=0;i<66;i++)raw[i]=new BigInteger[66*66];
        for(int x=0;x<165;x++)foreach(var z in G.Rows[x]){
            var a=Tri[x];var b=Tri[z.Col];
            foreach(var p in Perm)foreach(var q in Perm){
                int i=H[a[p[0]],b[q[0]]],j=H[a[p[1]],b[q[1]]],r=H[a[p[2]],b[q[2]]];
                raw[r][66*i+j]-=p[3]*q[3]*z.Value;
            }
        }
        var outp=new M[66];for(int i=0;i<66;i++)outp[i]=B21Mixed.Pack(raw[i],2*G.Den,66,66);return outp;
    }
    internal static M[] Slopes(int m,M[][] principal,Conn[] gs){
        BigInteger den=1;
        foreach(int s in B21Mixed.Subs[m])if(gs[m^s].Count!=0)
            foreach(var P in principal[s])if(P.Count!=0)den=B21Mixed.Lcm(den,P.Den*gs[m^s].Den);
        var raw=new BigInteger[11][];for(int i=0;i<11;i++)raw[i]=new BigInteger[66*66];
        foreach(int s in B21Mixed.Subs[m]){
            var c=gs[m^s];if(c.Count==0)continue;
            for(int q=0;q<66;q++){
                var p=principal[s][q];if(p.Count==0)continue;
                int a=Ax[q][0],b=Ax[q][1];var fac=den/(c.Den*p.Den);
                for(int i=0;i<66;i++)foreach(var y in p.Rows[i]){
                    var t=fac*y.Value;int row=66*i;
                    for(int r=0;r<11;r++)if(!c.Gamma[r,a,b].IsZero)raw[r][row+y.Col]-=t*c.Gamma[r,a,b];
                    if(a==b){
                        var u=2*t;
                        foreach(var x in c.Act[a][y.Col])raw[a][row+x.Col]-=u*x.Value;
                    }else{
                        foreach(var x in c.Act[a][y.Col])raw[b][row+x.Col]-=t*x.Value;
                        foreach(var x in c.Act[b][y.Col])raw[a][row+x.Col]-=t*x.Value;
                    }
                }
            }
        }
        var ans=new M[11];for(int a=0;a<11;a++)ans[a]=B21Mixed.Pack(raw[a],den,66,66);return ans;
    }
    internal static M Evaluate(M zero,M[] l,M[] p,int[] k,int scale){
        var ls=new List<M>();var cs=new List<int>();ls.Add(zero);cs.Add(1);
        for(int i=0;i<11;i++)if(k[i]!=0&&l[i].Count!=0){ls.Add(l[i]);cs.Add(scale*k[i]);}
        for(int q=0;q<66;q++){
            int t=k[Ax[q][0]]*k[Ax[q][1]];if(t!=0&&p[q].Count!=0){ls.Add(p[q]);cs.Add(scale*t);}
        }
        BigInteger den=1;foreach(var a in ls)den=B21Mixed.Lcm(den,a.Den);
        var outp=new BigInteger[66*66];
        for(int i=0;i<ls.Count;i++){
            var a=ls[i];var z=cs[i]*den/a.Den;
            for(int j=0;j<66;j++)foreach(var x in a.Rows[j])outp[66*j+x.Col]+=z*x.Value;
        }
        return B21Mixed.Pack(outp,den,66,66);
    }
    internal static void Reverse(M x,M y,int m){
        var raw=new BigInteger[66*66];var g=BigInteger.GreatestCommonDivisor(x.Den,y.Den);
        var a=y.Den/g;var b=x.Den/g;
        for(int i=0;i<66;i++){
            foreach(var z in x.Rows[i])raw[i+66*z.Col]+=z.Value*a;
            foreach(var z in y.Rows[i])raw[66*i+z.Col]-=z.Value*b;
        }
        for(int i=0;i<raw.Length;i++)if(!raw[i].IsZero)throw new Exception("EH reverse routing at "+m+" entry "+i);
    }
    internal static void Initialize(){
        int n=0;
        for(int i=0;i<11;i++)for(int j=i;j<11;j++){Ax[n]=new[]{i,j};H[i,j]=H[j,i]=n++;}
        n=0;for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)Tri[n++]=new[]{i,j,k};
    }
    static int Main(string[] args){
        try{
            B21Mixed.Load(args[0]);Initialize();
            var p=new M[128][];var c=new Conn[128];var rK=new M[128];
            using(var rd=B21Mixed.Zipped(args[1])){
                for(int m=0;m<128;m++){if(m%8==0)B21Mixed.Control();p[m]=Principal(B21Mixed.ReadMat(rd,165));}
                for(int m=0;m<128;m++)c[m]=Build(B21Mixed.ReadMat(rd,11));
                for(int m=0;m<128;m++)rK[m]=B21Mixed.ReadMat(rd,66);
            }
            using(var f=File.Create(args[2]))using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest)))
            using(var info=new StreamWriter(args[3])){
                for(int m=0;m<128;m++){
                    if(m%4==0)B21Mixed.Control();
                    var l=Slopes(m,p,c);var zero=m==0?rK[0]:Evaluate(rK[m],l,p[m],K,-1);
                    B21Mixed.WriteMat(w,zero);int a=0,b=0;var counts=new List<int>();
                    foreach(var x in l){a+=x.Count;counts.Add(x.Count);B21Mixed.WriteMat(w,x);}
                    foreach(var x in p[m]){b+=x.Count;counts.Add(x.Count);B21Mixed.WriteMat(w,x);Reverse(x,x,m);}
                    for(int j=0;j<12;j++){
                        var k=new int[11];if(j<11)k[j]=1;var kr=new int[11];
                        for(int i=0;i<11;i++)kr[i]=-k[i]-B21Mixed.Momentum[m][Dual[i]]+B21Mixed.Momentum[0][Dual[i]];
                        Reverse(Evaluate(zero,l,p[m],k,1),Evaluate(zero,l,p[m],kr,1),m);
                    }
                    info.WriteLine("{0} {1} {2} {3} {4}",m,zero.Count,a,b,string.Join(" ",counts));
                    if(m%32==31)Console.WriteLine("entire quadratic HH symbol through mask "+m);
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
