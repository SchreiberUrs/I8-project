using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using System.Diagnostics;

internal static class B21Mixed
{
    internal struct Entry {
        internal int Col;
        internal BigInteger Value;
        internal Entry(int col,BigInteger value){Col=col;Value=value;}
    }
    internal struct Pair {
        internal int Col,Value;
        internal Pair(int col,int value){Col=col;Value=value;}
    }
    internal struct Term {
        internal int F,B,W;
    }
    internal sealed class Mat {
        internal BigInteger Den=1;
        internal Entry[][] Rows;
        internal int Count;
        internal Mat(int rows){Rows=new Entry[rows][];}
    }
    static readonly Entry[] Empty=new Entry[0];
    internal static readonly int[][] Subs=new int[128][];
    internal static Mat[] Frame=new Mat[128],Form=new Mat[128];
    internal static Mat[][] Wave={new Mat[128],new Mat[128]};
    static Term[][] Kernel=new Term[352][];
    internal static Pair[][][] Wedge=new Pair[11][][],Spin=new Pair[11][][];
    internal static Pair[][] Metric;
    internal static int[][] Momentum=new int[128][];
    internal static BigInteger ReadInt(BinaryReader r){return new BigInteger(r.ReadBytes(r.ReadInt32()));}
    internal static void WriteInt(BinaryWriter w,BigInteger z){byte[] bytes=z.ToByteArray();w.Write(bytes.Length);w.Write(bytes);}
    internal static BigInteger Lcm(BigInteger a,BigInteger b){return a/BigInteger.GreatestCommonDivisor(a,b)*b;}
    internal static void Control(){
        DirectoryInfo here=new DirectoryInfo(Directory.GetCurrentDirectory());
        foreach(var d in new[]{here.Parent,here.Parent.Parent})
            foreach(var flag in new[]{"STOP","PAUSE"})
                if(File.Exists(Path.Combine(d.FullName,flag)))throw new OperationCanceledException(flag);
    }
    internal static Mat ReadMat(BinaryReader r,int n){
        Mat m=new Mat(n);m.Den=ReadInt(r);
        for(int i=0;i<n;i++){int k=r.ReadInt32();var row=k==0?Empty:new Entry[k];for(int j=0;j<k;j++)row[j]=new Entry(r.ReadInt32(),ReadInt(r));m.Rows[i]=row;m.Count+=k;}
        return m;
    }
    internal static void WriteMat(BinaryWriter w,Mat m){
        WriteInt(w,m.Den);
        foreach(var row in m.Rows){w.Write(row.Length);foreach(var q in row){w.Write(q.Col);WriteInt(w,q.Value);}}
    }
    internal static Pair[][] ReadSmall(BinaryReader r){
        var m=new Pair[r.ReadInt32()][];
        for(int i=0;i<m.Length;i++){int k=r.ReadInt32();var row=new Pair[k];for(int j=0;j<k;j++)row[j]=new Pair(r.ReadInt32(),r.ReadInt32());m[i]=row;}
        return m;
    }
    internal static Mat ReadStored(BinaryReader r){return ReadMat(r,330);}
    internal static BinaryReader Zipped(string path){return new BinaryReader(new GZipStream(File.OpenRead(path),CompressionMode.Decompress));}
    internal static void Load(string path){
        using(var r=Zipped(path)){
            for(int m=0;m<128;m++){
                var list=new List<int>();for(int s=m;;s=(s-1)&m){list.Add(s);if(s==0)break;}Subs[m]=list.ToArray();
                Frame[m]=ReadMat(r,11);
            }
            for(int m=0;m<128;m++)Form[m]=ReadMat(r,330);
            for(int z=0;z<2;z++)for(int m=0;m<128;m++)Wave[z][m]=ReadMat(r,1);
            for(int i=0;i<352;i++){var row=new Term[r.ReadInt32()];for(int j=0;j<row.Length;j++){row[j].F=r.ReadInt32();row[j].B=r.ReadInt32();row[j].W=r.ReadInt32();}Kernel[i]=row;}
            for(int i=0;i<11;i++)Wedge[i]=ReadSmall(r);
            for(int i=0;i<11;i++)Spin[i]=ReadSmall(r);
            Metric=ReadSmall(r);
            for(int m=0;m<128;m++){Momentum[m]=new int[11];for(int i=0;i<11;i++)Momentum[m][i]=r.ReadInt32();}
            if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();
        }
    }
    internal static Mat Pack(BigInteger[] raw,BigInteger den,int nr,int nc){
        var result=new Mat(nr);var row=new List<Entry>();BigInteger divisor=den;
        for(int i=0;i<nr;i++){
            row.Clear();int off=i*nc;
            for(int j=0;j<nc;j++){
                var z=raw[off+j];if(z.IsZero)continue;
                row.Add(new Entry(j,z));if(!divisor.IsOne)divisor=BigInteger.GreatestCommonDivisor(divisor,z);
            }
            result.Rows[i]=row.Count==0?Empty:row.ToArray();result.Count+=row.Count;
        }
        result.Den=den/divisor;
        if(!divisor.IsOne)foreach(var a in result.Rows)for(int j=0;j<a.Length;j++)a[j].Value/=divisor;
        return result;
    }
    internal static Mat Flat(Mat x){
        var raw=new BigInteger[330*352];
        foreach(var w in x.Rows[0])foreach(var t in Kernel[w.Col])raw[352*t.F+t.B]+=t.W*w.Value;
        return Pack(raw,x.Den,330,352);
    }
    internal static Mat Product(int m,Mat[] left,Mat[] right,bool spinFrame){
        var raw=new BigInteger[330*352];BigInteger den=1;
        foreach(var s in Subs[m])if(left[s].Count>0&&right[m^s].Count>0)den=Lcm(den,left[s].Den*right[m^s].Den);
        foreach(var s in Subs[m]){
            var a=left[s];var b=right[m^s];if(a.Count==0||b.Count==0)continue;
            var scale=den/(a.Den*b.Den);
            for(int i=0;i<330;i++){
                int off=i*352;
                foreach(var u in a.Rows[i]){
                    var xu=scale.IsOne?u.Value:scale*u.Value;
                    if(spinFrame){
                        int spin=u.Col%32;
                        foreach(var v in b.Rows[u.Col/32])raw[off+32*v.Col+spin]+=xu*v.Value;
                    }else{
                        foreach(var v in b.Rows[u.Col])raw[off+v.Col]+=xu*v.Value;
                    }
                }
            }
        }
        return Pack(raw,den,330,352);
    }
    internal static void Build(string inp,string outFile,string stats){
        Load(inp);var timer=Stopwatch.StartNew();
        using(var file=File.Create(outFile))
        using(var w=new BinaryWriter(new GZipStream(file,CompressionLevel.Fastest)))
        using(var info=new StreamWriter(stats)){
            for(int id=0;id<2;id++){
                var flat=new Mat[128];var right=new Mat[128];
                for(int m=0;m<128;m++){if(m%16==0)Control();flat[m]=Flat(Wave[id][m]);}
                for(int m=0;m<128;m++){if(m%8==0)Control();right[m]=Product(m,flat,Frame,true);}
                flat=null;
                for(int m=0;m<128;m++){
                    if(m%8==0)Control();
                    var full=Product(m,Form,right,false);WriteMat(w,full);
                    info.WriteLine("{0} {1} {2} {3}",id,m,full.Count,full.Den);
                }
                Console.WriteLine("completed mixed spinor {0} in {1:F2}s cumulative",id,timer.Elapsed.TotalSeconds);
            }
        }
    }
    internal static Mat[][] Open(string path){
        var m=new[]{new Mat[128],new Mat[128]};
        using(var r=Zipped(path)){for(int j=0;j<2;j++)for(int i=0;i<128;i++)m[j][i]=ReadStored(r);if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();}
        return m;
    }
    static int Main(string[] a){
        try{if(a.Length==4&&a[0]=="build"){Build(a[1],a[2],a[3]);return 0;}
            if(a.Length==4&&a[0]=="sew"){B21Sew.Run(a[1],a[2],a[3]);return 0;}
            throw new ArgumentException("build or sew plus three paths");
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
