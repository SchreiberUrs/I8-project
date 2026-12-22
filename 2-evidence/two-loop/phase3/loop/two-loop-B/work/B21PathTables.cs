using System;
using System.IO;
using System.Reflection;
using System.Linq;
internal static class B21PathTables {
    static Type T=typeof(A22Flow);const BindingFlags F=BindingFlags.Static|BindingFlags.NonPublic;
    static void Set(string n,object v){T.GetField(n,F).SetValue(null,v);}
    static object Call(string n,params object[] v){return T.GetMethod(n,F).Invoke(null,v);}
    static void Row(StreamWriter w,string tag,long[] vals){w.WriteLine(tag+" "+string.Join(" ",vals));}
    static void Main(string[] a){
        Set("word","HHHHHCCSS");Set("k",2);Set("ward",true);Set("tight",true);Set("dressed",true);
        Set("off",0);Set("hp",0);Set("hm",0);Set("noSingleton",0);Call("Weights");
        var axes=new[]{new[]{4,-4,0,0,0,-2,-2,-1,1},new[]{0,0,0,0,0,2,-2,1,-1}};Call("Setup",new object[]{axes});
        var e=(Array)T.GetField("edge",F).GetValue(null);var P=(long[][][])Call("Paths",0,3);var G=(long[][][])Call("Paths",3,5);
        using(var wr=new StreamWriter(a[0])){
            for(int i=0;i<3;i++)for(int j=0;j<3;j++){
                var d=new long[512];
                for(int m=0;m<512;m++){d[m]=-1;if(e.GetValue(i,j,m)==null)continue;
                    object[] arg={i,j,-1,m,0};if(!(bool)Call("Local",arg))throw new Exception("absent local");d[m]=(int)arg[4];}
                Row(wr,"d "+i+" "+j,d);Row(wr,"p "+i+" "+j,P[i][j]);
            }
            for(int i=0;i<2;i++)for(int j=0;j<2;j++)Row(wr,"f "+i+" "+j,G[i][j]);
            for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)Row(wr,"c "+i+" "+j+" "+k,(long[])Call("Cubic",i,j,k));
            for(int i=0;i<3;i++)for(int j=0;j<2;j++)for(int k=0;k<2;k++)Row(wr,"g "+i+" "+j+" "+k,(long[])Call("Cubic",3+j,3+k,i));
        }
    }
}

