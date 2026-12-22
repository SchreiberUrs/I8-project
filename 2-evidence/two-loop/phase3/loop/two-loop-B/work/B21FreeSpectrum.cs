using System;
using System.IO;
using System.Reflection;

internal static class B21FreeSpectrum
{
    const BindingFlags Flags=BindingFlags.Static|BindingFlags.NonPublic;
    static readonly Type T=typeof(A22Flow);
    static void Set(string k,object v){T.GetField(k,Flags).SetValue(null,v);}
    static object Call(string k,params object[] a){return T.GetMethod(k,Flags).Invoke(null,a);}
    static long[] Cubic(int a,int b,int c){return (long[])Call("Cubic",a,b,c);}
    static void Count(StreamWriter o,int dim,int fp,int a,int b,int c,long[] x,long[] y){
        int paired=0,split=0;
        for(int m=0;m<256;m++){
            if(x[m]==0||y[511^m]==0)continue;
            if((m&128)!=0)split++;else paired++;
        }
        if(paired+split>0)o.WriteLine(dim+" "+fp+" "+a+" "+b+" "+c+" "+paired+" "+split);
    }
    static void Main(string[] args){
        int dim=int.Parse(args[1]);Set("word","HHHHHCCSS");Set("k",dim);Set("ward",true);Set("tight",true);Set("dressed",true);
        Set("off",0);Set("hp",0);Set("hm",0);Set("noSingleton",0);Call("Weights");
        var x=new[]{4,-4,0,0,0,-2,-2,-1,1};var y=new[]{0,0,0,0,0,2,-2,1,-1};
        var axes=dim==1?new[]{x}:new[]{x,y};Call("Setup",new object[]{axes});
        using(var outp=new StreamWriter(args[0])){
            for(int a=0;a<3;a++)for(int b=a;b<3;b++)for(int c=b;c<3;c++){
                var v=Cubic(a,b,c);Count(outp,dim,0,a,b,c,v,v);
            }
            for(int a=0;a<3;a++)for(int g=3;g<5;g++)for(int h=3;h<5;h++){
                Count(outp,dim,1,a,g,h,Cubic(g,h,a),Cubic(h,g,a));
            }
        }
    }
}
