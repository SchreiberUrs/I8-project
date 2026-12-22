using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;

internal static class B21SiteRules {
    internal static readonly List<int>[] Roots=new List<int>[512];
    static readonly int[,] Degree=new int[512,25];
    static readonly uint[,] Weights=new uint[512,25];
    static readonly HashSet<int>[,,] Pairs=new HashSet<int>[512,5,5];
    static readonly int[,] EndDegree=new int[512,2];

    static B21SiteRules(){
        for(int m=0;m<512;m++){
            for(int ab=0;ab<25;ab++)Degree[m,ab]=3;
            for(int e=0;e<2;e++)EndDegree[m,e]=3;
        }
        var path=Environment.GetEnvironmentVariable("B21_SITE_FILTER");
        bool rootOnly=Environment.GetEnvironmentVariable("B21_ROOT_ONLY")=="1";
        foreach(var line in File.ReadLines(path)){
            var r=line.Split(' ').Select(int.Parse).ToArray();int m=r[1];
            if(r[0]==0)Roots[m]=r.Skip(2).ToList();
            else if(!rootOnly && r[0]==1){
                int ab=Index(r[2],r[3]);Degree[m,ab]=r[4];Weights[m,ab]=(uint)r[5];
             }else if(!rootOnly && r[0]==2)EndDegree[m,r[2]]=r[3];
            else if(!rootOnly && r[0]==3 && Environment.GetEnvironmentVariable("B21_POLY_ONLY")!="1"){
                int a=r[2],b=r[3];var forward=new HashSet<int>();var reverse=a==b?forward:new HashSet<int>();
                foreach(int t in r.Skip(4)){forward.Add(t);reverse.Add((t%529)*529+t/529);}
                Pairs[m,a,b]=forward;Pairs[m,b,a]=reverse;
            }
        }
        if(Roots.Any(r=>r==null))throw new InvalidDataException("missing stationary partition");
    }
    static int Index(int a,int b){return Math.Min(a,b)*5+Math.Max(a,b);}
    internal static int Ceiling(int a,int b,int c,int m){
        if(c<0)return Degree[m,Index(a,b)];
        if(a==4 && b==4 && c==1)return EndDegree[m,1];
        if(a<3 && b<3 && c<3 && a!=b && a!=c && b!=c)return EndDegree[m,0];
        return 3;
    }
    internal static bool Incidence(int a,int b,int m,int[] x,int[] y){
        var s=Pairs[m,a,b];if(s==null)return true;
        int k=(64*x[0]+x[1]+264)*529+64*y[0]+y[1]+264;return s.Contains(k);
    }
    internal static bool Possible(int a,int b,int m,int x,int y){
        int ab=Index(a,b);
        if(Degree[m,ab]==3)return true;
        if((x&1)!=0||(y&1)!=0||Math.Abs(x)>4||Math.Abs(y)>4)return false;
        int slot=((x+4)/2)*5+(y+4)/2;
        return (Weights[m,ab]&(1u<<slot))!=0;
    }
}
