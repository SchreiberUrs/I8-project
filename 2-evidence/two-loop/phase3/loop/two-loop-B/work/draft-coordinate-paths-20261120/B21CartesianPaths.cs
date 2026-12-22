using System;
using System.Collections.Generic;
using System.IO;
using System.IO.Compression;
using System.Linq;

partial class A22Flow {
    struct Bits:IEquatable<Bits>{
        internal ulong a,b,c,d,e,f;
        internal void Put(int i){
            ulong v=1UL<<(i&63);switch(i>>6){case 0:a|=v;break;case 1:b|=v;break;case 2:c|=v;break;case 3:d|=v;break;case 4:e|=v;break;default:f|=v;break;}
        }
        internal void Or(Bits x){a|=x.a;b|=x.b;c|=x.c;d|=x.d;e|=x.e;f|=x.f;}
        internal bool Any(){return (a|b|c|d|e|f)!=0;}
        internal ulong Block(int i){switch(i){case 0:return a;case 1:return b;case 2:return c;case 3:return d;case 4:return e;default:return f;}}
        public bool Equals(Bits x){return a==x.a&&b==x.b&&c==x.c&&d==x.d&&e==x.e&&f==x.f;}
        public override bool Equals(object x){return x is Bits&&Equals((Bits)x);}
        public override int GetHashCode(){unchecked{int h=a.GetHashCode();h=h*31+b.GetHashCode();h=h*31+c.GetHashCode();h=h*31+d.GetHashCode();h=h*31+e.GetHashCode();return h*31+f.GetHashCode();}}
    }
    sealed class CartEdge{
        internal Bits[] rows;internal Dictionary<Bits,Bits> cache=new Dictionary<Bits,Bits>();
        internal Bits Apply(Bits input){
            Bits outp;if(cache.TryGetValue(input,out outp))return outp;outp=new Bits();
            for(int j=0;j<6;j++){ulong u=input.Block(j);int baseId=j*64;
                while(u!=0){int z=Trailing(u);outp.Or(rows[baseId+z]);u&=u-1;}}
            cache.Add(input,outp);return outp;
        }
    }
    static int Trailing(ulong u){
        int n=0;if((u&0xffffffffUL)==0){n+=32;u>>=32;}if((u&0xffffUL)==0){n+=16;u>>=16;}
        if((u&0xffUL)==0){n+=8;u>>=8;}if((u&0xfUL)==0){n+=4;u>>=4;}
        if((u&3UL)==0){n+=2;u>>=2;}if((u&1UL)==0)n++;return n;
    }
    static int[] sz={66,165,352};static int[][][] CW;static Bits[][] prop;
    static List<int>[,,] raw;static CartEdge[,,] CE;static Bits[] all;
    static int[] DU={5,6,7,8,9,0,1,2,3,4,10};
    static int VW(int i,int t){return 2*((i==t?1:0)-(i==DU[t]?1:0));}
    static void CartInputs(){
        var lists=new[]{new List<int[]>(),new List<int[]>(),new List<int[]>()};
        for(int i=0;i<11;i++){
            for(int j=i;j<11;j++)lists[0].Add(new[]{-VW(i,4)-VW(j,4),-VW(i,2)-VW(j,2),0});
            for(int j=i+1;j<11;j++)for(int k=j+1;k<11;k++)lists[1].Add(new[]{-VW(i,4)-VW(j,4)-VW(k,4),-VW(i,2)-VW(j,2)-VW(k,2),0});
            for(int s=0;s<32;s++)lists[2].Add(new[]{VW(i,4)+1-2*((s>>4)&1),VW(i,2)+1-2*((s>>2)&1),0});
        }
        CW=lists.Select(a=>a.ToArray()).ToArray();all=new Bits[3];prop=new Bits[3][];
        using(var r=new BinaryReader(File.OpenRead(Environment.GetEnvironmentVariable("B21_FREE_COORDINATES"))))for(int a=0;a<3;a++){
            prop[a]=new Bits[sz[a]];for(int i=0;i<sz[a];i++){
                all[a].Put(i);int c=r.ReadInt32();for(int j=0;j<c;j++)prop[a][i].Put(r.ReadInt32());
                if(!prop[a][i].Any())throw new Exception("null free row");
            }
            if(a==2&&r.BaseStream.ReadByte()!=-1)throw new InvalidDataException();
        }
        raw=new List<int>[512,3,3];
        using(var f=File.OpenRead(Environment.GetEnvironmentVariable("B21_LOCAL_COORDINATES")))
        using(var r=new BinaryReader(new BufferedStream(new GZipStream(f,CompressionMode.Decompress),1048576))){
            while(true){
                int m;try{m=r.ReadInt32();}catch(EndOfStreamException){break;}
                int a=r.ReadInt32(),b=r.ReadInt32(),z=r.ReadInt32();var fw=new List<int>(z);var bw=a==b?null:new List<int>(z);
                for(int v=0;v<z;v++){int k=r.ReadInt32();fw.Add(k);if(bw!=null)bw.Add((k%512)*512+k/512);}
                if(raw[m,a,b]!=null)throw new InvalidDataException("repeated block");raw[m,a,b]=fw;if(bw!=null)raw[m,b,a]=bw;
            }
        }
    }
    static bool Legal(int a,int b,int m,int d,int i,int j){
        var x=CW[a][i];var y=CW[b][j];int l=q[m,0]+x[0]+y[0],r=q[m,1]+x[1]+y[1];
        return Fits(l,r,0,d)&&B21SiteRules.Possible(a,b,m,l,r)&&B21SiteRules.Incidence(a,b,m,x,y);
    }
    static void CartSetup(){
        if(CW==null)CartInputs();CE=new CartEdge[3,3,N];
        for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int m=1;m<N;m++){
            if(edge[a,b,m]==null)continue;int d;if(!Local(a,b,-1,m,out d))throw new Exception("lost edge");
            var rr=new Bits[sz[a]];var x=raw[m,a,b];
            if(x==null){
                // No measured operator at this mask. Keep all A22-allowed field-weight pairs.
                for(int i=0;i<sz[a];i++)for(int j=0;j<sz[b];j++)if(Legal(a,b,m,d,i,j))rr[i].Or(prop[b][j]);
            }else foreach(int k in x){
                int i=k/512,j=k%512;if(Legal(a,b,m,d,i,j))rr[i].Or(prop[b][j]);
            }
            if(rr.Any(t=>t.Any()))CE[a,b,m]=new CartEdge{rows=rr};else contacts[a][b][m]=0;
        }
    }
    internal static bool PhysicalWord(int[] f,int[] m){
        var u=all[f[0]];for(int j=0;j<m.Length;j++){var e=CE[f[j],f[j+1],m[j]];if(e==null)return false;u=e.Apply(u);if(!u.Any())return false;}return true;
    }
    static long[][][] CartPaths(){
        CartSetup();var final=new long[3][][];
        for(int a=0;a<3;a++){
            Controls();var st=new Dictionary<Bits,long>[N,3];st[0,a]=new Dictionary<Bits,long>{{all[a],1}};
            final[a]=new long[3][];for(int b=0;b<3;b++)final[a][b]=new long[N];
            for(int m=0;m<N;m++)for(int f=0;f<3;f++){
                var cur=st[m,f];if(cur==null)continue;
                foreach(var v in cur)final[a][f][m]+=v.Value;
                int r=full^m;for(int s=r;s>0;s=(s-1)&r)for(int b=0;b<3;b++){
                    var t=CE[f,b,s];if(t==null)continue;var dest=st[m|s,b];
                    foreach(var z in cur){var p=t.Apply(z.Key);if(!p.Any())continue;if(dest==null){dest=new Dictionary<Bits,long>();st[m|s,b]=dest;}
                        long old;dest.TryGetValue(p,out old);dest[p]=checked(old+z.Value);}
                }
                st[m,f]=null;
            }
        }
        return final;
    }
}

