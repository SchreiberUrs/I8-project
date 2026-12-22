using System;
using System.Collections.Generic;
using System.Linq;

internal static class B21BareRules {
    static int[][] originals;static int[] code;
    static readonly string seed="HHHHHCCSS";
    static readonly int[] x={4,-4,0,0,0,-2,-2,-1,1},y={0,0,0,0,0,2,-2,1,-1};
    internal static void Setup(string word,int off,int[,] q){
        int n=1<<word.Length;originals=new int[n][];code=new int[n];
        for(int j=0;j<word.Length;j++){
            int m=1<<j;if((off&m)!=0)continue;
            var ls=Enumerable.Range(0,9).Where(i=>seed[i]==word[j]&&x[i]==q[m,0]&&y[i]==q[m,1]).Select(i=>1<<i).ToArray();
            if(ls.Length==0)throw new Exception("unrecognized original singleton");
            originals[m]=ls;code[m]=ls.Sum();
        }
    }
    internal static int Cache(int m){return code[m];}
    internal static int Ceiling(int a,int b,int c,int m){
        var rows=originals[m];return rows==null?3:rows.Max(z=>B21SiteRules.Ceiling(a,b,c,z));
    }
    internal static bool Possible(int a,int b,int m,int[] A,int[] B,int sx,int sy){
        var rows=originals[m];if(rows==null)return true;
        foreach(int z in rows)if(B21SiteRules.Incidence(a,b,z,A,B)&&B21SiteRules.Possible(a,b,z,sx,sy))return true;
        return false;
    }
}

