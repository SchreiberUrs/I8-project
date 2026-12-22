using System;
using System.IO;
using System.Numerics;
using System.Collections.Generic;

internal sealed class B21Moment
{
    struct Basis {internal int A,B,C;internal BigInteger Coeff;}
    struct Mono {internal int Period,Scale;internal int[] Indices;}
    struct Tag {internal int Mean,Scale;}
    Basis[][] Bases;Mono[][] Means;Tag[][][] Signs;
    internal BigInteger Den;
    internal int[][] Codes;
    static int[] Dual={5,6,7,8,9,0,1,2,3,4,10};
    static int Dot(int[] x,int[] y){int s=0;for(int i=0;i<11;i++)s+=x[i]*y[Dual[i]];return s;}
    internal B21Moment(string name){
        using(var r=B21Mixed.Zipped(name)){
            Den=B21Mixed.ReadInt(r);Bases=new Basis[r.ReadInt32()][];
            for(int i=0;i<Bases.Length;i++){
                var row=new Basis[r.ReadInt32()];for(int j=0;j<row.Length;j++){
                    row[j].A=r.ReadInt32();row[j].B=r.ReadInt32();row[j].C=r.ReadInt32();row[j].Coeff=B21Mixed.ReadInt(r);
                }Bases[i]=row;
            }
            Means=new Mono[r.ReadInt32()][];
            for(int i=0;i<Means.Length;i++){
                var row=new Mono[r.ReadInt32()];for(int j=0;j<row.Length;j++){
                    row[j].Period=r.ReadInt32();row[j].Scale=r.ReadInt32();var v=new int[r.ReadInt32()];
                    for(int k=0;k<v.Length;k++)v[k]=r.ReadInt32();row[j].Indices=v;
                }Means[i]=row;
            }
            Signs=new Tag[2][][];Codes=new int[2][];
            for(int q=0;q<2;q++){
                int n=r.ReadInt32();Signs[q]=new Tag[n][];Codes[q]=new int[n];
                for(int i=0;i<n;i++){
                    Codes[q][i]=r.ReadInt32();var row=new Tag[r.ReadInt32()];
                    for(int j=0;j<row.Length;j++){row[j].Mean=r.ReadInt32();row[j].Scale=r.ReadInt32();}Signs[q][i]=row;
                }
            }
            for(int q=0;q<2;q++){
                int[] x=new int[11],y=new int[11];for(int i=0;i<11;i++)x[i]=r.ReadInt32();for(int i=0;i<11;i++)y[i]=r.ReadInt32();
                var result=At(x,y);
                for(int s=0;s<2;s++)for(int j=0;j<Codes[s].Length;j++)if(result[s][j]!=B21Mixed.ReadInt(r))throw new Exception("triangle reference "+s+" "+j);
            }
            if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();
        }
    }
    internal BigInteger[][] At(int[] x,int[] y){
        var v=new int[22];var diff=new int[11];
        for(int i=0;i<11;i++){v[i]=x[i];v[11+i]=y[i];diff[i]=x[i]-y[i];}
        var mass=new[]{Dot(x,x),Dot(y,y),Dot(diff,diff)};var power=new BigInteger[3,11];
        for(int n=0;n<3;n++){power[n,0]=1;for(int j=1;j<11;j++)power[n,j]=mass[n]*power[n,j-1];}
        var periods=new BigInteger[Bases.Length];
        for(int i=0;i<periods.Length;i++)foreach(var m in Bases[i])periods[i]+=m.Coeff*power[0,m.A]*power[1,m.B]*power[2,m.C];
        var means=new BigInteger[Means.Length];
        for(int i=0;i<means.Length;i++)foreach(var m in Means[i]){
            long c=m.Scale;checked{foreach(int a in m.Indices)c*=v[a];}if(c!=0)means[i]+=c*periods[m.Period];
        }
        var outp=new BigInteger[2][];
        for(int s=0;s<2;s++){
            var b=new BigInteger[Codes[s].Length];outp[s]=b;
            for(int i=0;i<b.Length;i++)foreach(var f in Signs[s][i])b[i]+=f.Scale*means[f.Mean];
        }
        return outp;
    }
}
