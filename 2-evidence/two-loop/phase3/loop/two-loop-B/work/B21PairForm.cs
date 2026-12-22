using System;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Collections.Generic;
using M=B21Mixed.Mat;

internal static class B21PairForm
{
    static int Main(string[] a){
        try{
            B21Form.Setup();
            using(var r=B21Mixed.Zipped(a[0]))using(var f=File.Create(a[1]))
            using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest)))using(var log=new StreamWriter(a[2])){
                for(int m=0;m<128;m++){
                    B21Mixed.Control();var dens=B21Mixed.ReadMat(r,330);var cs=new M[11];
                    for(int j=0;j<11;j++)cs[j]=B21Mixed.ReadMat(r,165);
                    var flux=B21Mixed.ReadMat(r,66);var p=new int[11];
                    for(int i=0;i<11;i++)p[i]=r.ReadInt32();
                    var info=new List<int>();B21Form.Mixed(flux,p,w,info);B21Form.CC(dens,cs,p,w,info);
                    log.WriteLine(m+" "+string.Join(" ",info));
                }
                if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}

