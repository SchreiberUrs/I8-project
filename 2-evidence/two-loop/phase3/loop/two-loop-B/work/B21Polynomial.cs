using System;
using System.IO;
using System.IO.Compression;
using System.Collections.Generic;
using System.Numerics;
using System.Globalization;

// Contract the two complete Pauli switches with the open density for all loop-coordinate monomials.
class B21Polynomial {
    const int Four=330, Pairs=66, Axes=11, Size=Pairs*Pairs*Axes;
    struct Entry {
        public int Other, Pair, Value;
        public Entry(int o,int p,int v) { Other=o; Pair=p; Value=v; }
    }
    struct Mark {
        public int Left,Right;
        public BigInteger Value;
        public Mark(int l,int r,BigInteger v) {Left=l;Right=r;Value=v;}
    }
    static void Check() {
        foreach(string root in new string[]{"..","../.."})
            foreach(string f in new string[]{"STOP","PAUSE"})
                if(File.Exists(Path.Combine(root,f)))throw new Exception("Control "+f);
    }
    static BinaryReader Read(string path) {
        return new BinaryReader(new GZipStream(File.OpenRead(path),CompressionMode.Decompress));
    }
    static void Main(string[] args) {
        CultureInfo.CurrentCulture=CultureInfo.InvariantCulture;
        long[] spin=new long[Four*Four*Axes];
        using(BinaryReader rd=Read(args[0]))
            for(int t=0;t<Axes;t++)for(int i=0;i<Four*Four;i++)spin[Axes*i+t]=rd.ReadInt64();
        List<Mark> marks=new List<Mark>();
        using(var rr=new StreamReader(new GZipStream(File.OpenRead(args[1]),CompressionMode.Decompress))) {
            BigInteger.Parse(rr.ReadLine());
            string line;
            while((line=rr.ReadLine())!=null) {
                string[] tok=line.Split(' ');
                marks.Add(new Mark(int.Parse(tok[0]),int.Parse(tok[1]),BigInteger.Parse(tok[2])));
            }
        }
        var basis=new Entry[4][][];
        using(BinaryReader rd=Read(args[2])) {
            for(int v=0;v<4;v++) {
                basis[v]=new Entry[Four][];
                for(int i=0;i<Four;i++) {
                    basis[v][i]=new Entry[rd.ReadInt32()];
                    for(int j=0;j<basis[v][i].Length;j++)
                        basis[v][i][j]=new Entry(rd.ReadInt32(),rd.ReadInt32(),rd.ReadInt32());
                }
            }
        }
        int limit=args.Length>4?int.Parse(args[4]):4;
        if(limit<1 || limit>4)throw new ArgumentException("axis block count");
        using(var w=new StreamWriter(args[3],false,new System.Text.UTF8Encoding(false))) {
            for(int v=0;v<limit;v++) {
                Check();var accum=new BigInteger[2*Size];var inner=new long[2*Size];
                var seen=new bool[Pairs*Pairs];var hits=new List<int>();int step=0;
                foreach(Mark m in marks) {
                    if((step++ % 128)==0)Check();
                    foreach(Entry left in basis[v][m.Left])foreach(Entry right in basis[0][m.Right]) {
                        int pair=left.Pair*Pairs+right.Pair, pos=pair*Axes;
                        if(!seen[pair]){seen[pair]=true;hits.Add(pair);}
                        int a=(left.Other*Four+right.Other)*Axes,b=(right.Other*Four+left.Other)*Axes;
                        int scale=left.Value*right.Value;
                        checked {
                            for(int t=0;t<Axes;t++) {
                                inner[pos+t]+=scale*spin[a+t];inner[Size+pos+t]+=scale*spin[b+t];
                            }
                        }
                    }
                    foreach(int pair in hits) {
                        int pos=pair*Axes;seen[pair]=false;
                        for(int order=0;order<2;order++)for(int t=0;t<Axes;t++) {
                            int z=order*Size+pos+t;long a=inner[z];
                            if(a!=0) {accum[z]+=m.Value*a;inner[z]=0;}
                        }
                    }
                    hits.Clear();
                }
                int nonzero=0;
                for(int o=0;o<2;o++)for(int a=0;a<Pairs;a++)for(int b=0;b<Pairs;b++)for(int t=0;t<Axes;t++) {
                    BigInteger sum=accum[o*Size+(a*Pairs+b)*Axes+t];
                    if(!sum.IsZero){
                        w.WriteLine("{0} {1} {2} {3} {4} {5}",v,o,a,b,t,sum);nonzero++;
                    }
                }
                w.Flush();Console.WriteLine("axis block {0}: {1} nonzero polarization coefficients",v,nonzero);
            }
        }
    }
}
