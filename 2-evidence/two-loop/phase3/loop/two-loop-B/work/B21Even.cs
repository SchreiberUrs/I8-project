using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;
using M=B21Mixed.Mat;

internal static class B21Even
{
    static int[] Dual={5,6,7,8,9,0,1,2,3,4,10};
    static int[,] HI=new int[11,11];static int[] Hdual=new int[66],Hw=new int[66];static List<int> Heta=new List<int>();
    static int[][] H=new int[66][];
    static M[] Read(BinaryReader r){
        var a=new M[89];for(int j=0;j<89;j++)a[j]=B21Mixed.ReadMat(r,165);return a;
    }
    static BigInteger[] Dense(M a,int cols){
        var outp=new BigInteger[a.Rows.Length*cols];
        for(int i=0;i<a.Rows.Length;i++)foreach(var z in a.Rows[i])outp[cols*i+z.Col]=z.Value;
        return outp;
    }
    static void Add(M a,BigInteger scale,BigInteger[] dest,bool reverse,int cols){
        if(scale.IsZero)return;
        for(int i=0;i<a.Rows.Length;i++)foreach(var z in a.Rows[i])dest[reverse?cols*z.Col+i:cols*i+z.Col]+=scale*z.Value;
    }
    static void Check(M[] x,int[] p){
        BigInteger den=1;foreach(var a in x)den=B21Mixed.Lcm(den,a.Den);
        var z=new BigInteger[165*66];Add(x[0],den/x[0].Den,z,false,66);
        for(int i=0;i<11;i++)Add(x[1+i],-p[i]*den/x[1+i].Den,z,false,66);
        foreach(var v in z)if(!v.IsZero)throw new Exception("CH(p)=constant");
        var cons=new BigInteger[165*165];
        for(int i=0;i<11;i++){
            var lin=x[12+i];var b=new BigInteger[165*165];var sc=den/lin.Den;
            Add(lin,sc,b,false,165);Add(lin,sc,b,true,165);Add(lin,-p[i]*sc,cons,false,165);
            for(int j=0;j<11;j++){
                var q=x[23+HI[i,j]];sc=den/q.Den;
                Add(q,-(i==j?2:1)*p[j]*sc,b,false,165);
                if(i<=j){
                    Add(q,p[i]*p[j]*sc,cons,false,165);
                    var mat=Dense(q,165);for(int ii=0;ii<165;ii++)foreach(var u in q.Rows[ii])if(mat[u.Col*165+ii]!=u.Value)throw new Exception("CC quadratic transpose");
                }
            }
            foreach(var v in b)if(!v.IsZero)throw new Exception("CC linear transpose "+i);
        }
        foreach(var v in cons)if(!v.IsZero)throw new Exception("CC constant transpose");
    }
    static BigInteger Bracket(int field,M x,BigInteger[] y){
        BigInteger sum=0;int nc=field==0?66:165;
        for(int i=0;i<165;i++){
            var u=B21Mixed.Metric[i][0];var row=x.Rows[i];if(row.Length==0)continue;
            BigInteger z=0,t=0;int st=nc*u.Col;
            foreach(var e in row){
                if(field==1){var v=B21Mixed.Metric[e.Col][0];z+=v.Value*e.Value*y[st+v.Col];}
                else {z+=Hw[e.Col]*e.Value*y[st+Hdual[e.Col]];if(Heta.Contains(e.Col))t+=e.Value;}
            }
            if(field==0){
                BigInteger h=0;foreach(var a in Heta)h+=y[st+a];
                z=9*z-2*t*h;
            }
            sum+=u.Value*z;
        }
        return sum;
    }
    static void Evaluate(int m,int field,M[] left,M[] right,BinaryReader r,StreamWriter w){
        var wd=B21Mixed.ReadInt(r);int cnt=r.ReadInt32();var ai=new int[cnt];var bi=new int[cnt];var vals=new BigInteger[cnt];
        int offset=field==0?1:12,cols=field==0?66:165;BigInteger den=1;
        for(int i=0;i<cnt;i++){
            ai[i]=r.ReadInt32()+offset;bi[i]=r.ReadInt32()+offset;vals[i]=B21Mixed.ReadInt(r);
            var a=left[ai[i]];var b=right[bi[i]];if(a.Count>0&&b.Count>0)den=B21Mixed.Lcm(den,a.Den*b.Den);
        }
        var ds=new Dictionary<int,BigInteger[]>();BigInteger outp=0;int nz=0;
        for(int i=0;i<cnt;i++){
            var a=left[ai[i]];var b=right[bi[i]];if(a.Count==0||b.Count==0)continue;
            BigInteger[] d;
            if(!ds.TryGetValue(bi[i],out d)){d=Dense(b,cols);ds[bi[i]]=d;}
            var z=Bracket(field,a,d);
            if(!z.IsZero){
                if(nz==0&&(m==0||m==4||m==35||m==96))w.WriteLine("q {0} {1} {2} {3} {4} {5}",m,field,ai[i]-offset,bi[i]-offset,z,a.Den*b.Den*(field==0?9:1));
                outp+=vals[i]*z*(den/(a.Den*b.Den));nz++;
            }
        }
        w.WriteLine("s {0} {1} {2} {3} {4}",m,field,nz,outp,den*wd*(field==0?9:1));
    }
    static int Main(string[] a){
        try{
            B21Mixed.Load(a[0]);int n=0;
            for(int i=0;i<11;i++)for(int j=i;j<11;j++){H[n]=new[]{i,j};HI[i,j]=HI[j,i]=n++;}
            for(int h=0;h<66;h++){int i=H[h][0],j=H[h][1];Hw[h]=i==j?2:1;Hdual[h]=HI[Dual[i],Dual[j]];if(Dual[i]==j)Heta.Add(h);}
            var pure=new M[128][];
            using(var r=B21Mixed.Zipped(a[1]))for(int m=0;m<128;m++)pure[m]=Read(r);
            using(var f=B21Mixed.Zipped(a[2]))using(var k=B21Mixed.Zipped(a[3]))using(var w=new StreamWriter(a[4])){
                for(int m=0;m<128;m++){
                    B21Mixed.Control();var p=new int[11];for(int i=0;i<11;i++)p[i]=k.ReadInt32();
                    var paired=Read(f);Check(paired,p);
                    for(int side=0;side<2;side++)Evaluate(m,side,paired,pure[127^m],k,w);
                    if(m%16==15)Console.WriteLine("paired form routing and integrated two-mark words through "+m);
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}

