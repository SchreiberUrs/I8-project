using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;
using System.Diagnostics;
using M=B21Mixed.Mat;
using Block=B21ThreeForm.Block;

internal static class B21Coupled
{
    const int Dim=78,N=165;
    static int[] Dual={5,6,7,8,9,0,1,2,3,4,10};
    internal static int[][] D={new int[67],new int[165]},S={new int[67],new int[165]};
    static bool[] Trace=new bool[66];static int[] Index=new int[Dim*Dim*Dim];
    static Block[,,,] Operators=new Block[2,128,2,2];
    static int[][] Mom=new int[128][];static int[] Pair;static B21Moment Moment;
    internal static void Metrics(){
        var hi=new int[11,11];int n=0;
        for(int i=0;i<11;i++)for(int j=i;j<11;j++){hi[i,j]=hi[j,i]=n++;}
        for(int i=0;i<11;i++)for(int j=i;j<11;j++){
            int h=hi[i,j];D[0][h]=hi[Dual[i],Dual[j]];S[0][h]=i==j?18:9;Trace[h]=Dual[i]==j;
        }
        D[0][66]=66;S[0][66]=-2;
        for(int i=0;i<N;i++){D[1][i]=B21Mixed.Metric[i][0].Col;S[1][i]=B21Mixed.Metric[i][0].Value;}
    }
    internal static M Extend(M a,int output,int input,bool transpose,int sign){
        int nr=D[output].Length,nc=D[input].Length;var vals=new BigInteger[nr*nc];
        for(int ii=0;ii<a.Rows.Length;ii++)foreach(var e in a.Rows[ii]){
            int i=transpose?e.Col:ii,j=transpose?ii:e.Col;var v=sign*e.Value;
            vals[i*nc+j]+=v;
            if(output==0&&Trace[i]){vals[66*nc+j]+=v;if(input==0&&Trace[j])vals[66*nc+66]+=v;}
            if(input==0&&Trace[j])vals[i*nc+66]+=v;
        }
        return B21Mixed.Pack(vals,a.Den,nr,nc);
    }
    static void Forms(BinaryReader r,int paired,int m){
        var ch=new M[Dim];var hc=new M[Dim];var cc=new M[Dim];
        ch[77]=Extend(B21Mixed.ReadMat(r,N),1,0,false,1);
        for(int a=0;a<11;a++){
            var u=B21Mixed.ReadMat(r,N);ch[a]=Extend(u,1,0,false,1);hc[a]=Extend(u,0,1,true,-1);
        }
        for(int a=0;a<77;a++)cc[a]=B21Mixed.ReadMat(r,N);
        Operators[paired,m,1,0]=B21ThreeForm.Build(ch);Operators[paired,m,0,1]=B21ThreeForm.Build(hc);
        Operators[paired,m,1,1]=B21ThreeForm.Build(cc);
    }
    static void Prepare(string[] a){
        B21Mixed.Load(a[0]);Metrics();
        using(var r=B21Mixed.Zipped(a[1]))using(var q=B21Mixed.Zipped(a[2]))using(var h=B21Mixed.Zipped(a[3])){
            for(int m=0;m<128;m++){
                if(m%4==0)B21Mixed.Control();Forms(r,0,m);Forms(q,1,m);
                var hh=new M[Dim];
                for(int j=0;j<78;j++){int ix=j==0?77:j-1;hh[ix]=Extend(B21Mixed.ReadMat(h,66),0,0,false,1);}
                Operators[0,m,0,0]=B21ThreeForm.Build(hh);
            }
        }
        Moment=new B21Moment(a[4]);for(int i=0;i<Index.Length;i++)Index[i]=-1;
        for(int i=0;i<Moment.Codes[0].Length;i++)Index[Moment.Codes[0][i]]=i;
        var ps=File.ReadAllLines(a[5]);for(int i=0;i<128;i++)Mom[i]=Array.ConvertAll(ps[i].Split(' '),int.Parse);
        Pair=Array.ConvertAll(ps[128].Split(' '),int.Parse);
    }
    static BigInteger Value(StreamWriter w,int m,int u,int role,int f,int g,Block A,Block B,Block C,int[] p,int[] P){
        BigInteger total=0;int nz=0;long cycles=0;
        var d=A.Den*B.Den*C.Den*(f==0?9:1)*(g==0?9:1);
        if(A.Count>0&&B.Count>0&&C.Count>0){
            var weights=Moment.At(p,P)[0];var sums=new BigInteger[weights.Length];
            B21ThreeForm.Contract(A,B,C,D[f],S[f],D[g],S[g],D[1],S[1],Index,Dim,sums,ref cycles);
            bool keep=(m==0&&u==32)||(m==0&&u==3)||(m==4&&u==32)||(m==32&&u==8)||(m==3&&u==12)||(m==36&&u==2);
            for(int i=0;i<weights.Length;i++)if(!sums[i].IsZero){
                if(w!=null&&keep&&nz==0)w.WriteLine("q {0} {1} {2} {3} {4} {5} {6} {7}",m,u,role,f,g,Moment.Codes[0][i],sums[i],d);
                nz++;total+=sums[i]*weights[i];
            }
        }
        if(w!=null)w.WriteLine("s {0} {1} {2} {3} {4} {5} {6} {7} {8}",m,u,role,f,g,nz,cycles,total,d*Moment.Den);
        return total;
    }
    static void Cases(StreamWriter w,int m,int u,int v,int role){
        int ma=role==0?m:u,mb=role==0?u:m,pa=role==0?1:0,pb=1-pa;
        var p=new int[11];var P=new int[11];
        for(int i=0;i<11;i++){p[i]=Mom[ma][i]+pa*Pair[i];P[i]=-Mom[v][i];}
        for(int f=0;f<2;f++)for(int g=0;g<2;g++){
            if((f==1&&g==1)||(role==1&&f==0&&g==0))continue;
            var A=Operators[pa,ma,f,1];var B=Operators[pb,mb,g,f];var C=Operators[0,v,g,1];
            var total=Value(w,m,u,role,f,g,A,B,C,p,P);
            if((m==0&&u==32)||(m==4&&u==32)||(m==32&&u==8)||(m==3&&u==12)||(m==36&&u==2)){
                var rp=new int[11];var rt=new int[11];for(int i=0;i<11;i++){rp[i]=-P[i];rt[i]=-p[i];}
                var reverse=Value(null,m,u,role,g,f,C,Operators[pb,mb,f,g],A,rp,rt);
                var reverseB=Operators[pb,mb,f,g];
                if(total*reverseB.Den!=reverse*B.Den)throw new Exception("full routed reverse "+m+" "+u+" "+role+" "+f+" "+g);
                var d=A.Den*B.Den*C.Den*(f==0?9:1)*(g==0?9:1)*Moment.Den;
                w.WriteLine("r {0} {1} {2} {3} {4} {5} {6}",m,u,role,f,g,total,d);
            }
        }
    }
    static int Main(string[] a){
        try{
            Prepare(a);
            foreach(int m in Array.ConvertAll(a[7].Split(','),int.Parse)){
                B21Mixed.Control();var time=Stopwatch.StartNew();int rest=127^m;
                using(var w=new StreamWriter(Path.Combine(a[6],"m"+m.ToString("D3")+".txt"))){
                    for(int u=(rest-1)&rest;u>0;u=(u-1)&rest){
                        B21Mixed.Control();int v=rest^u;if(v==0)continue;Cases(w,m,u,v,0);if(u<v)Cases(w,m,u,v,1);
                    }
                }
                Console.WriteLine("coupled even paired mask {0} in {1:F2}s",m,time.Elapsed.TotalSeconds);
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
