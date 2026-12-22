using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using System.Diagnostics;
using E=B21Mixed.Entry;
using P=B21Mixed.Pair;
using M=B21Mixed.Mat;

internal static class B21Spin
{
    static M[] VolumeLeft=new M[128],PauliFlat=new M[128],Tri=new M[128],O3=new M[128];
    static M[,] Omega=new M[128,11],W=new M[2,128];static M[] End=new M[2];
    static P[][][] Blade=new P[165][][];
    internal static int[][] Axes=new int[165][];
    static int[][] Momentum=new int[128][],External=new int[2][];
    internal static readonly int[] Route={1,2,1,-1,3,2,-1,1,3,2,1};
    internal static void Load(string a){
        int n=0;
        for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)Axes[n++]=new[]{i,j,k};
        using(var r=B21Mixed.Zipped(a)){
            for(int m=0;m<128;m++)O3[m]=B21Mixed.ReadMat(r,165);
            for(int m=0;m<128;m++)VolumeLeft[m]=B21Mixed.ReadMat(r,11);
            for(int m=0;m<128;m++)PauliFlat[m]=B21Mixed.ReadMat(r,352);
            for(int m=0;m<128;m++)for(int j=0;j<11;j++)Omega[m,j]=B21Mixed.ReadMat(r,32);
            for(int j=0;j<165;j++)Blade[j]=B21Mixed.ReadSmall(r);
            for(int m=0;m<128;m++){Momentum[m]=new int[11];for(int i=0;i<11;i++)Momentum[m][i]=r.ReadInt32();}
            for(int j=0;j<2;j++){
                External[j]=new int[11];for(int i=0;i<11;i++)External[j][i]=r.ReadInt32();
                for(int m=0;m<128;m++)W[j,m]=B21Mixed.ReadMat(r,1);
                End[j]=B21Mixed.ReadMat(r,1);
            }
            if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();
        }
        for(int m=0;m<128;m++){
            var a0=O3[m];var raw=new BigInteger[165*32*32];
            for(int i=0;i<165;i++)foreach(var z in a0.Rows[i])for(int t=0;t<32;t++)
                foreach(var e in Blade[z.Col][t])raw[(i*32+t)*32+e.Col]+=z.Value*e.Value;
            Tri[m]=B21Mixed.Pack(raw,a0.Den,165*32,32);
        }
    }
    static M Frames(int m,M[] aa,M[] bb,bool right){
        BigInteger den=1;var raw=new BigInteger[352*352];
        foreach(var s in B21Mixed.Subs[m])if(aa[s].Count>0&&bb[m^s].Count>0)
            den=B21Mixed.Lcm(den,aa[s].Den*bb[m^s].Den);
        foreach(var s in B21Mixed.Subs[m]){
            var a=aa[s];var b=bb[m^s];if(a.Count==0||b.Count==0)continue;
            var factor=den/(a.Den*b.Den);
            if(right){
                for(int i=0;i<352;i++)foreach(var p in a.Rows[i]){
                    var h=factor*p.Value;int spin=p.Col%32;
                    foreach(var q in b.Rows[p.Col/32])raw[352*i+32*q.Col+spin]+=h*q.Value;
                }
            }else{
                for(int i=0;i<11;i++)foreach(var p in a.Rows[i]){
                    var h=factor*p.Value;
                    for(int k=0;k<32;k++)foreach(var q in b.Rows[32*p.Col+k])raw[352*(32*i+k)+q.Col]+=h*q.Value;
                }
            }
        }
        return B21Mixed.Pack(raw,den,352,352);
    }
    internal static void Coordinates(int[] t,int pos,out int i,out int j,out int a,out int sign){
        a=t[pos];i=pos==0?t[1]:t[0];j=pos==2?t[1]:t[2];sign=pos==1?1:-1;
    }
    static M Constant(int m,M pauli){
        BigInteger den=pauli.Den;
        foreach(int s in B21Mixed.Subs[m]){
            int t=m^s;if(Tri[t].Count==0)continue;
            for(int j=0;j<11;j++)if(Omega[s,j].Count!=0)den=B21Mixed.Lcm(den,Tri[t].Den*Omega[s,j].Den);
        }
        var raw=new BigInteger[352*352];var f=den/pauli.Den;
        for(int i=0;i<352;i++)foreach(var z in pauli.Rows[i])raw[i*352+z.Col]=z.Value*f;
        foreach(int s in B21Mixed.Subs[m]){
            var tr=Tri[m^s];if(tr.Count==0)continue;
            var scalars=new BigInteger[11];
            for(int a=0;a<11;a++)if(Omega[s,a].Count!=0)scalars[a]=den/(tr.Den*Omega[s,a].Den);
            for(int n=0;n<165;n++)for(int p=0;p<3;p++){
                int i,j,a,sg;Coordinates(Axes[n],p,out i,out j,out a,out sg);
                var om=Omega[s,a];if(om.Count==0)continue;
                var scale=sg*scalars[a];
                for(int b=0;b<32;b++){
                    int pos=(32*i+b)*352+32*j,rev=(32*j+b)*352+32*i;
                    foreach(var x in tr.Rows[32*n+b]){
                        var z=scale*x.Value;
                        foreach(var y in om.Rows[x.Col]){var w=z*y.Value;raw[pos+y.Col]+=w;raw[rev+y.Col]-=w;}
                    }
                }
            }
        }
        return B21Mixed.Pack(raw,den,352,352);
    }
    internal static BigInteger[] Kinetic(M tr,int[] k){
        var raw=new BigInteger[352*352];
        for(int n=0;n<165;n++)for(int p=0;p<3;p++){
            int i,j,a,sg;Coordinates(Axes[n],p,out i,out j,out a,out sg);
            int w=sg*k[a];if(w==0)continue;
            for(int s=0;s<32;s++){
                int pos=(32*i+s)*352+32*j,rev=(32*j+s)*352+32*i;
                foreach(var e in tr.Rows[n*32+s]){var z=w*e.Value;raw[pos+e.Col]+=z;raw[rev+e.Col]-=z;}
            }
        }
        return raw;
    }
    static int TestTranspose(M x,int m){
        var tr=Tri[m];var k=Kinetic(tr,Momentum[m]);var c=new BigInteger[352*352];
        for(int i=0;i<352;i++)foreach(var z in x.Rows[i]){c[352*i+z.Col]+=z.Value;c[352*z.Col+i]+=z.Value;}
        var d=BigInteger.GreatestCommonDivisor(x.Den,tr.Den);var s1=tr.Den/d;var s2=x.Den/d;
        for(int i=0;i<c.Length;i++)if(c[i]*s1!=k[i]*s2)throw new Exception("graded reverse routing "+m+" entry "+i);
        k=Kinetic(tr,Route);int cnt=0;Array.Clear(c,0,c.Length);
        for(int i=0;i<352;i++)foreach(var z in x.Rows[i])c[352*i+z.Col]=z.Value;
        for(int i=0;i<c.Length;i++)if(!(c[i]*s1+k[i]*s2).IsZero)cnt++;
        return cnt;
    }
    static void Currents(M[] constant){
        for(int leg=0;leg<2;leg++)for(int m=0;m<128;m++){
            if(m%8==0)B21Mixed.Control();
            BigInteger den=1;
            foreach(int t in B21Mixed.Subs[m])if(W[leg,t].Count!=0){
                den=B21Mixed.Lcm(den,W[leg,t].Den*constant[m^t].Den);
                den=B21Mixed.Lcm(den,W[leg,t].Den*Tri[m^t].Den);
            }
            var col=new BigInteger[352];
            foreach(int t in B21Mixed.Subs[m]){
                var wave=W[leg,t];if(wave.Count==0)continue;
                var w=new BigInteger[352];foreach(var x in wave.Rows[0])w[x.Col]=x.Value;
                var h=constant[m^t];var tr=Tri[m^t];
                var ca=den/(h.Den*wave.Den);var cb=den/(tr.Den*wave.Den);
                for(int i=0;i<352;i++){
                    BigInteger z=0;foreach(var x in h.Rows[i])if(!w[x.Col].IsZero)z+=w[x.Col]*x.Value;col[i]+=ca*z;
                }
                for(int n=0;n<165;n++)for(int pos=0;pos<3;pos++){
                    int a,b,j,sg;Coordinates(Axes[n],pos,out a,out b,out j,out sg);
                    var sc=sg*(External[leg][j]+Momentum[t][j])*cb;if(sc.IsZero)continue;
                    for(int d=0;d<32;d++){
                        BigInteger u=0,v=0;
                        foreach(var e in tr.Rows[n*32+d]){
                            if(!w[32*b+e.Col].IsZero)u+=e.Value*w[32*b+e.Col];
                            if(!w[32*a+e.Col].IsZero)v+=e.Value*w[32*a+e.Col];
                        }
                        col[a*32+d]+=sc*u;col[b*32+d]-=sc*v;
                    }
                }
            }
            var expected=new BigInteger[352];BigInteger refden=1;
            if(m==127){refden=End[leg].Den;foreach(var e in End[leg].Rows[0])expected[e.Col]=e.Value;}
            for(int i=0;i<352;i++)if(col[i]*refden!=expected[i]*den)throw new Exception("stationary Euler residual "+leg+" "+m+" "+i);
        }
    }
    static int Main(string[] args){
        try{
            B21Mixed.Load(args[0]);Load(args[1]);var w=Stopwatch.StartNew();var right=new M[128];var c=new M[128];
            for(int m=0;m<128;m++){if(m%8==0)B21Mixed.Control();right[m]=Frames(m,PauliFlat,B21Mixed.Frame,true);}
            using(var f=File.Create(args[2]))using(var b=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest)))
            using(var log=new StreamWriter(args[3])){
                for(int m=0;m<128;m++){
                    if(m%8==0)B21Mixed.Control();var p=Frames(m,VolumeLeft,right,false);c[m]=Constant(m,p);
                    int at=TestTranspose(c[m],m);
                    int[] count=new int[11];for(int n=0;n<165;n++)for(int j=0;j<32;j++)foreach(int a in Axes[n])count[a]+=2*Tri[m].Rows[32*n+j].Length;
                    log.WriteLine("{0} {1} {2} {3}",m,c[m].Count,at,string.Join(" ",count));
                    B21Mixed.WriteMat(b,c[m]);B21Mixed.WriteMat(b,Tri[m]);
                    if(m%32==31)Console.WriteLine("full affine RS block through {0}, {1:F1}s",m,w.Elapsed.TotalSeconds);
                }
            }
            Currents(c);Console.WriteLine("all 256 open Euler-current checks passed in {0:F1}s cumulative",w.Elapsed.TotalSeconds);return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
