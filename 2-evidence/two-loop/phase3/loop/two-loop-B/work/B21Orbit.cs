using System;
using System.IO;
using System.Reflection;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;

internal static class B21Orbit
{
    const BindingFlags F=BindingFlags.Static|BindingFlags.NonPublic;
    static Type t=typeof(A22Flow);
    static void Set(string key,object val){t.GetField(key,F).SetValue(null,val);}
    static object Get(string key){return t.GetField(key,F).GetValue(null);}
    static object Invoke(string key,params object[] a){return t.GetMethod(key,F).Invoke(null,a);}
    static Array edges;static int size;
    static bool Word(int[] field,int[] masks){
        ulong current=(1UL<<size)-1;
        for(int j=0;j<masks.Length;j++){
            var transfer=edges.GetValue(field[j],field[j+1],masks[j]);
            if(transfer==null)return false;
            current=(ulong)transfer.GetType().GetMethod("Map").Invoke(transfer,new object[]{current});if(current==0)return false;
        }
        return true;
    }
    static int Main(string[] args){try{return Run(args);}catch(Exception ex){Console.Error.WriteLine(ex);return 1;}}
    static int Run(string[] args){
        int[] w={4,-4,0,0,0,-2,-2,-1,1};
        Set("word","HHHHHCCSS");Set("k",1);Set("ward",true);Set("tight",true);Set("dressed",true);
        Set("off",0);Set("hp",0);Set("hm",0);Set("noSingleton",0);
        Invoke("Weights");var weights=new[]{w};
        var total=(long[])Invoke("Calculate",new object[]{weights});
        if(!total.SequenceEqual(new long[]{1369715540L,435839835L,7476831L}))throw new Exception("A22 inventory mismatch: "+string.Join(",",total));
        edges=(Array)Get("edge");size=((int[][][])Get("W"))[1].Length;
        using(var txt=new StreamWriter(args[0])){
            for(int m=0;m<128;m++){
                int a=128|m,b=256|(127^m);
                bool yes=Word(new[]{1,2,1},new[]{a,b});
                if(yes!=Word(new[]{1,2,1},new[]{b,a}))throw new Exception("two-switch reversal");
                txt.WriteLine("2 {0} {1}",m,yes?1:0);
            }
            var cubic=(long[])Invoke("Cubic",0,1,2);
            for(int m=0;m<128;m++){
                int a=128|m,b=256|(127^m);
                txt.WriteLine("4 {0} {1}",m,(cubic[a]!=0&&cubic[b]!=0)?1:0);
            }
            txt.WriteLine("7 {0}",Word(new[]{1,1},new[]{511})?1:0);
            for(int m=0;m<127;m++){
                int p=384|m,b=127^m;
                for(int f=0;f<2;f++){
                    bool y=Word(new[]{1,f,1},new[]{p,b});
                    if(y!=Word(new[]{1,f,1},new[]{b,p}))throw new Exception("even two-mark reversal");
                    txt.WriteLine("6 {0} {1} {2}",m,f,y?1:0);
                }
                for(int u=(b-1)&b;u>0;u=(u-1)&b){
                    int v=b^u;
                    if(v==0)continue;
                    for(int f=0;f<2;f++)for(int g=0;g<2;g++){
                        if(f==1&&g==1)continue;
                        var species=new[]{1,f,g,1};var back=new[]{1,g,f,1};
                        bool ext=Word(species,new[]{p,u,v});
                        if(ext!=Word(back,new[]{v,u,p}))throw new Exception("coupled exterior reversal");
                        txt.WriteLine("9 {0} {1} 0 {2} {3} {4}",m,u,f,g,ext?1:0);
                        if(u<v){
                            bool mid=Word(species,new[]{u,p,v});
                            if(mid!=Word(back,new[]{v,p,u}))throw new Exception("coupled middle reversal");
                            txt.WriteLine("9 {0} {1} 1 {2} {3} {4}",m,u,f,g,mid?1:0);
                        }
                    }
                    bool y=Word(new[]{1,1,1,1},new[]{p,u,v});
                    if(y!=Word(new[]{1,1,1,1},new[]{v,u,p}))throw new Exception("three form reversal");
                    txt.WriteLine("8 {0} {1} {2} {3}",m,u,0,y?1:0);
                    if(u<v){
                        y=Word(new[]{1,1,1,1},new[]{u,p,v});
                        if(y!=Word(new[]{1,1,1,1},new[]{v,p,u}))throw new Exception("middle form reversal");
                        txt.WriteLine("8 {0} {1} {2} {3}",m,u,1,y?1:0);
                    }
                }
            }
            long one=Word(new[]{1,1},new[]{511})?1:0,two=0,three=0;
            for(int x=1;x<511;x++){
                int rem=511^x;
                for(int f=0;f<3;f++){
                    if(Word(new[]{1,f,1},new[]{x,rem}))two++;
                    for(int y=(rem-1)&rem;y>0;y=(y-1)&rem)for(int g=0;g<3;g++)
                        if(Word(new[]{1,f,g,1},new[]{x,y,rem^y}))three++;
                }
            }
            if(two%2!=0||three%2!=0)throw new Exception("bounded Burnside");
            txt.WriteLine("11 {0} {1} {2}",one,two/2,three/2);
            var ghost=(long[])Invoke("Cubic",4,4,1);
            for(int m=0;m<128;m++){
                int paired=384|m,pure=127^m;
                txt.WriteLine("5 {0} {1}",m,(ghost[paired]!=0&&ghost[pure]!=0)?1:0);
            }
            for(int v=1;v<128;v++){
                int rest=127^v;for(int m=rest;;m=(m-1)&rest){
                    int a=128|m,b=256|(rest^m);
                    for(int j=0;j<2;j++){
                        var fields=j==0?new[]{1,0,2,1}:new[]{1,2,0,1};
                        var mark=j==0?new[]{v,a,b}:new[]{a,b,v};
                        bool y=Word(fields,mark);Array.Reverse(fields);Array.Reverse(mark);
                        if(y!=Word(fields,mark))throw new Exception("spin metric reversal");
                        txt.WriteLine("10 {0} {1} {2} {3}",v,m,j,y?1:0);
                    }
                    for(int j=0;j<3;j++){
                        int[] fields=j==0?new[]{1,1,2,1}:j==1?new[]{1,2,1,1}:new[]{1,2,2,1};
                        int[] marks=j==0?new[]{v,a,b}:j==1?new[]{a,b,v}:new[]{a,v,b};
                        bool y=Word(fields,marks);
                        Array.Reverse(fields);Array.Reverse(marks);if(y!=Word(fields,marks))throw new Exception("three-mark reversal");
                        txt.WriteLine("3 {0} {1} {2} {3}",v,m,j,y?1:0);
                    }
                    if(m==0)break;
                }
            }
        }
        Console.WriteLine(string.Join(" ",total));return 0;
    }
}
