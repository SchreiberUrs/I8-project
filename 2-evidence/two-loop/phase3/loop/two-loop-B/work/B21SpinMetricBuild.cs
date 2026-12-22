using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using M=B21Mixed.Mat;
using Core=B21MetricSpin;

internal static class B21SpinMetricBuild
{
    const int N=352,H=66;
    static M[,] Y=new M[2,128],Hp=new M[2,128];static M[,,] V=new M[2,128,11];
    static M[,] G0=new M[128,11];static M[] A=new M[128];
    static M[,,] Open=new M[2,128,12];
    static M[] Src=new M[128];
    static void Load(string f,string source){
        using(var r=B21Mixed.Zipped(f)){
            for(int m=0;m<128;m++)for(int l=0;l<2;l++){
                Y[l,m]=B21Mixed.ReadMat(r,N);for(int i=0;i<11;i++)V[l,m,i]=B21Mixed.ReadMat(r,N);Hp[l,m]=B21Mixed.ReadMat(r,1);
            }
        }
        using(var r=B21Mixed.Zipped(source))for(int m=0;m<128;m++)Src[m]=B21Mixed.ReadMat(r,1);
    }
    static void Geometry(int m){
        var x=Core.X[m];var a=new BigInteger[55*H];var d=Core.Dual;
        for(int b=0;b<55;b++){
            int i=Core.Blade[b][0],j=Core.Blade[b][1];
            foreach(var z in x.Rows[11*d[i]+j])a[b*H+z.Col]+=z.Value;
            foreach(var z in x.Rows[11*d[j]+i])a[b*H+z.Col]-=z.Value;
        }
        A[m]=B21Mixed.Pack(a,2*x.Den,55,H);
        for(int mu=0;mu<11;mu++){
            BigInteger den=x.Den;var full=new BigInteger[121*H];
            foreach(int s in B21Mixed.Subs[m]){
                int t=m^s;den=Core.Den(den,Core.C[s,mu],Core.X[t],1);den=Core.Den(den,Core.B[s],Core.GB[t,mu],1);
            }
            var si=Core.Mom[m][mu]*den/x.Den;
            if(!si.IsZero)for(int i=0;i<11;i++)for(int j=0;j<11;j++)
                foreach(var z in x.Rows[11*i+j])full[H*(11*d[i]+j)+z.Col]+=si*z.Value;
            foreach(int s in B21Mixed.Subs[m]){
                int t=m^s;var c=Core.C[s,mu];var xx=Core.X[t];
                if(c.Count!=0&&xx.Count!=0){
                    var sc=den/(c.Den*xx.Den);
                    for(int i=0;i<11;i++)foreach(var k in c.Rows[i]){
                        var ss=sc*k.Value;
                        for(int j=0;j<11;j++){
                            foreach(var z in xx.Rows[11*k.Col+j])full[H*(11*d[i]+j)+z.Col]+=ss*z.Value;
                            foreach(var z in xx.Rows[11*j+i])full[H*(11*d[j]+k.Col)+z.Col]-=ss*z.Value;
                        }
                    }
                }
                var b=Core.B[s];var gb=Core.GB[t,mu];
                if(b.Count==0||gb.Count==0)continue;var sb=den/(b.Den*gb.Den);
                for(int i=0;i<11;i++)foreach(var bl in b.Rows[i])for(int j=0;j<11;j++){
                    int h=Core.HI[i,j];var ss=sb*bl.Value;foreach(var g in gb.Rows[j])full[H*(11*bl.Col+g.Col)+h]-=ss*g.Value;
                }
            }
            var anti=new BigInteger[55*H];
            for(int i=0;i<11;i++)for(int j=i;j<11;j++)for(int h=0;h<H;h++){
                var v=full[H*(11*i+j)+h];if(v!=-full[H*(11*j+i)+h])throw new Exception("varied spin connection "+m+" "+mu+" "+i+" "+j+" "+h);
                if(i<j)anti[H*Core.IJ[i,j]+h]=v;
            }
            G0[m,mu]=B21Mixed.Pack(anti,den,55,H);
        }
    }
    static void Add(M left,M right,BigInteger den,BigInteger[] raw){
        if(left.Count==0||right.Count==0)return;var sc=den/(left.Den*right.Den);
        for(int i=0;i<N;i++)foreach(var z in left.Rows[i]){
            var ls=right.Rows[z.Col];if(ls.Length==0)continue;var s=sc*z.Value;
            foreach(var e in ls)raw[i*H+e.Col]+=s*e.Value;
        }
    }
    static void Calc(int l,int m,BinaryWriter w,StreamWriter log){
        var raw=new BigInteger[12][];for(int j=0;j<12;j++)raw[j]=new BigInteger[N*H];
        BigInteger den=1;
        foreach(int s in B21Mixed.Subs[m]){
            int t=m^s;den=Core.Den(den,Y[l,s],Core.X[t],1);
            for(int mu=0;mu<11;mu++){
                var v=V[l,s,mu];den=Core.Den(den,v,G0[t,mu],1);den=Core.Den(den,v,A[t],1);den=Core.Den(den,v,Core.T[t],2);
            }
        }
        foreach(int s in B21Mixed.Subs[m]){
            int t=m^s;Add(Y[l,s],Core.X[t],den,raw[0]);var T=Core.T[t];
            for(int mu=0;mu<11;mu++){
                var v=V[l,s,mu];Add(v,G0[t,mu],den,raw[0]);Add(v,A[t],den,raw[1+mu]);
                if(v.Count==0||T.Count==0)continue;var sc=den/(2*v.Den*T.Den);
                for(int i=0;i<N;i++)foreach(var e in v.Rows[i]){
                    var next=T.Rows[e.Col];if(next.Length==0)continue;var x=sc*e.Value;
                    foreach(var q in next){
                        var ax=Core.Blade[q.Col];int r=ax[0],k=ax[1];var y=x*q.Value;
                        raw[1+k][i*H+Core.HI[r,mu]]+=y;raw[1+r][i*H+Core.HI[k,mu]]-=y;
                    }
                }
            }
        }
        var counts=new List<int>();for(int j=0;j<12;j++){
            var a=B21Mixed.Pack(raw[j],den,N,H);Open[l,m,j]=a;counts.Add(a.Count);B21Mixed.WriteMat(w,a);
        }
        log.WriteLine(l+" "+m+" "+string.Join(" ",counts));
    }
    static void Checks(int l,int m){
        BigInteger d=2*Hp[l,m].Den;var J=Core.Res[l];if(m==127)d=B21Mixed.Lcm(d,J.Den);
        if(m<127)d=B21Mixed.Lcm(d,Src[m].Den);
        foreach(int s in B21Mixed.Subs[m])for(int j=0;j<12;j++){
            int t=m^s;var a=Open[l,s,j];d=Core.Den(d,a,Core.Metric[t],1);d=Core.Den(d,a,Core.W[1-l,t],1);
        }
        var Weyl=new BigInteger[N];var stress=new BigInteger[H];var pair=new int[11];
        for(int i=0;i<11;i++)pair[i]=-Core.Mom[m][i]-Core.External[0][Core.Dual[i]]-Core.External[1][Core.Dual[i]];
        foreach(int s in B21Mixed.Subs[m]){
            int t=m^s;var metric=Core.Metric[t];var wt=Core.W[1-l,t];
            var hm=new BigInteger[H];foreach(var e in metric.Rows[0])hm[e.Col]=e.Value;
            for(int j=0;j<12;j++){
                var a=Open[l,s,j];if(a.Count==0)continue;
                if(metric.Count!=0){
                    var sc=(j==0?1:Core.Mom[t][j-1])*(d/(a.Den*metric.Den));
                    if(!sc.IsZero)for(int i=0;i<N;i++){
                        BigInteger z=0;foreach(var h in a.Rows[i])if(!hm[h.Col].IsZero)z+=h.Value*hm[h.Col];
                        Weyl[i]+=sc*z;
                    }
                }
                if(m<127&&wt.Count!=0){
                    var sc=(j==0?1:pair[j-1])*(d/(a.Den*wt.Den));
                    if(!sc.IsZero)foreach(var e in wt.Rows[0])foreach(var h in a.Rows[e.Col])stress[h.Col]+=sc*e.Value*h.Value;
                }
            }
        }
        if(m==127)foreach(var q in J.Rows[0])Weyl[q.Col]-=4*(d/J.Den)*q.Value;
        foreach(var q in Hp[l,m].Rows[0])Weyl[q.Col]+=3*(d/(2*Hp[l,m].Den))*q.Value;
        for(int i=0;i<N;i++)if(!Weyl[i].IsZero)throw new Exception("local Weyl test "+l+" "+m+" "+i+" "+Weyl[i]);
        if(m<127){
            foreach(var q in Src[m].Rows[0])if(q.Col<H)stress[q.Col]-=(l==1?1:-1)*(d/Src[m].Den)*q.Value;
            for(int i=0;i<H;i++)if(!stress[i].IsZero)throw new Exception("independent variational stress "+l+" "+m+" "+i+" "+stress[i]+"/"+d);
        }
    }
    static int Main(string[] a){
        try{
            Core.Load(a[0],a[1]);Load(a[2],a[3]);
            using(var f=File.Create(a[4]))using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest)))using(var log=new StreamWriter(a[5])){
                for(int m=0;m<128;m++){
                    B21Mixed.Control();Geometry(m);for(int l=0;l<2;l++){Calc(l,m,w,log);Checks(l,m);}
                    if(m%8==7)Console.WriteLine("full metric-spin Hessian through mask "+m);
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}

