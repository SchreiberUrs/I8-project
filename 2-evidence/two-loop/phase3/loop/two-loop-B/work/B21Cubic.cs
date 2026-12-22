using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;
using System.Diagnostics;
using E=B21Mixed.Entry;
using P=B21Mixed.Pair;
using M=B21Mixed.Mat;

// Two dressed H-C-RS cubic vertices with one external gravitino at each endpoint.
internal static class B21Cubic
{
    static M[][] X=new M[67][];static M[][][] V=new M[67][][];
    static M[][] Base;static int[,,] Change=new int[330,11,11];
    static int[] Opp=new int[67],Dual={5,6,7,8,9,0,1,2,3,4,10};
    static int Bits(int v){int n=0;while(v!=0){v&=v-1;n++;}return n;}
    static void Prepare(string path){
        var idx=new Dictionary<int,int>();var masks=new List<int>();
        for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int c=b+1;c<11;c++)for(int d=c+1;d<11;d++){
            int m=(1<<a)|(1<<b)|(1<<c)|(1<<d);idx[m]=masks.Count;masks.Add(m);
        }
        for(int x=0;x<330;x++)for(int i=0;i<11;i++){
            int m=masks[x];if((m&(1<<i))==0)continue;
            int rest=m^(1<<i);
            for(int j=0;j<11;j++)if((rest&(1<<j))==0){
                int s=(Bits(rest% (1<<i))+Bits(rest% (1<<j)))%2==0?1:-1;
                Change[x,i,j]=s*(1+idx[rest|(1<<j)]);
            }
        }
        int h=0;var pairs=new int[11,11];
        for(int i=0;i<11;i++)for(int j=i;j<11;j++){pairs[i,j]=h;pairs[j,i]=h++;}
        for(int i=0;i<11;i++)for(int j=i;j<11;j++)Opp[pairs[i,j]]=pairs[Dual[i],Dual[j]];Opp[66]=66;
        using(var r=B21Mixed.Zipped(path)){
            for(int n=0;n<67;n++){
                X[n]=new M[128];V[n]=new M[2][];
                for(int s=0;s<128;s++)X[n][s]=B21Mixed.ReadMat(r,11);
                for(int j=0;j<2;j++){
                    V[n][j]=new M[128];for(int s=0;s<128;s++)V[n][j][s]=B21Mixed.ReadMat(r,1);
                }
            }
            if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();
        }
    }
    static M Wedge(M X){
        var raw=new BigInteger[330*330];BigInteger tr=0;
        for(int a=0;a<11;a++)foreach(var b in X.Rows[a])if(a==b.Col)tr+=b.Value;
        for(int f=0;f<330;f++){
            raw[330*f+f]=-tr;
            for(int j=0;j<11;j++)foreach(var v in X.Rows[j]){
                int entry=Change[f,v.Col,j];
                if(entry!=0)raw[330*f+Math.Abs(entry)-1]+=entry>0?v.Value:-v.Value;
            }
        }
        return B21Mixed.Pack(raw,X.Den,330,330);
    }
    static M Combine(int m,M core,M[] wedge,M[] x,M[] old){
        BigInteger den=core.Den;var raw=new BigInteger[330*352];
        foreach(int s in B21Mixed.Subs[m]){
            var v=old[m^s];if(v.Count==0)continue;
            if(wedge[s].Count!=0)den=B21Mixed.Lcm(den,wedge[s].Den*v.Den);
            if(x[s].Count!=0)den=B21Mixed.Lcm(den,x[s].Den*v.Den);
        }
        var cc=den/core.Den;
        for(int i=0;i<330;i++)foreach(var z in core.Rows[i])raw[352*i+z.Col]=cc*z.Value;
        foreach(int s in B21Mixed.Subs[m]){
            var v=old[m^s];if(v.Count==0)continue;
            var u=wedge[s];var y=x[s];
            if(u.Count!=0){
                var sc=den/(u.Den*v.Den);
                for(int i=0;i<330;i++)foreach(var z in u.Rows[i]){
                    var a=sc*z.Value;
                    foreach(var b in v.Rows[z.Col])raw[352*i+b.Col]+=a*b.Value;
                }
            }
            if(y.Count!=0){
                var sc=den/(y.Den*v.Den);
                for(int i=0;i<330;i++)foreach(var z in v.Rows[i]){
                    int sp=z.Col%32;var a=sc*z.Value;
                    foreach(var b in y.Rows[z.Col/32])raw[352*i+32*b.Col+sp]+=a*b.Value;
                }
            }
        }
        return B21Mixed.Pack(raw,den,330,352);
    }
    static M[] Cubic(int h,int leg,StreamWriter log){
        var tangent=new M[128];var right=new M[128];var wedge=new M[128];var result=new M[128];
        for(int m=0;m<128;m++){if(m%16==0)B21Mixed.Control();tangent[m]=B21Mixed.Flat(V[h][leg][m]);wedge[m]=Wedge(X[h][m]);}
        for(int m=0;m<128;m++){
            if(m%8==0)B21Mixed.Control();right[m]=B21Mixed.Product(m,tangent,B21Mixed.Frame,true);
        }
        for(int m=0;m<128;m++){
            if(m%8==0)B21Mixed.Control();
            var external=B21Mixed.Product(m,B21Mixed.Form,right,false);
            result[m]=Combine(m,external,wedge,X[h],Base[leg]);
            var a=result[m];log.WriteLine("d {0} {1} {2} {3}",h,leg,m,a.Count);
            // Retain reproducible coordinate holdouts to compare the native cubic map with a direct action variation.
            if((h==0||h==52||h==66)&&(m==0||m==3||m==32||m==97||m==126)){
                int emitted=0;
                for(int i=0;i<330&&emitted<2;i++)if(a.Rows[i].Length>0){
                    var z=a.Rows[i][a.Rows[i].Length/2];log.WriteLine("q {0} {1} {2} {3} {4} {5} {6}",h,leg,m,i,z.Col,z.Value,a.Den);emitted++;
                }
            }
        }
        return result;
    }
    static void Sew(int h,M[] first,M[] second,StreamWriter w){
        var e=new int[11];e[4]=1;var de=B21Sew.Combine(e,B21Mixed.Wedge,165,330);var re=B21Sew.Combine(e,B21Mixed.Spin,352,352);
        for(int m=0;m<128;m++){
            if(m%8==0)B21Mixed.Control();var a=first[m];var b=second[127^m];var p=B21Mixed.Momentum[m];
            BigInteger v=0,u=0,t=0;
            if(m!=0&&m!=127&&a.Count!=0&&b.Count!=0){
                var dp=B21Sew.Combine(p,B21Mixed.Wedge,165,330);var rp=B21Sew.Combine(p,B21Mixed.Spin,352,352);
                var ae=B21Sew.Exterior(de,a);var be=B21Sew.Exterior(de,b);var ap=B21Sew.Exterior(dp,a);var bp=B21Sew.Exterior(dp,b);
                v=B21Sew.Bracket(ae,rp,be);
                u=B21Sew.Bracket(ae,re,bp);t=B21Sew.Bracket(ap,re,be);
            }
            w.WriteLine("s {0} {1} {2} {3} {4} {5}",h,m,v,u,t,a.Den*b.Den);
        }
    }
    static int Main(string[] a){
        try{
            B21Mixed.Load(a[0]);Base=B21Mixed.Open(a[1]);Prepare(a[2]);
            foreach(int h in Array.ConvertAll(a[4].Split(','),int.Parse)){
                B21Mixed.Control();var time=Stopwatch.StartNew();
                using(var log=new StreamWriter(Path.Combine(a[3],"h"+h.ToString("D2")+".txt"))){
                    var first=Cubic(h,0,log);var second=Cubic(Opp[h],1,log);
                    Sew(h,first,second,log);
                }
                Console.WriteLine("complete cubic metric direction {0} in {1:F2}s",h,time.Elapsed.TotalSeconds);
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
