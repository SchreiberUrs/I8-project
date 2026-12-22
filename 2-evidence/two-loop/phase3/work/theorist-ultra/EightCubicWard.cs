using System;
using System.Collections.Generic;
using System.IO;
class EightCubicWard {
    static readonly int[][] Words = { new[]{0,1,2},new[]{1,0,2},new[]{0,0,1},new[]{0,1,0} };
    static readonly int[] Coeff = {3,-2,2,-1};
    static readonly int[] Pop = new int[65536];
    static int Bits(uint z){return Pop[z&65535]+Pop[z>>16];}
    static void Add(Dictionary<uint,int> d,uint u,int c){int v;d.TryGetValue(u,out v);d[u]=v+c;}
    static void Add64(Dictionary<ulong,int> d,ulong u,int c){int v;d.TryGetValue(u,out v);d[u]=v+c;}
    static Dictionary<uint,int> Lower(Dictionary<uint,int> d,int k){
        var out0=new Dictionary<uint,int>();
        foreach(var kv in d){
            uint m=kv.Key;if(kv.Value==0)continue;
            uint available=((m>>(8*k))&~(m>>(8*(k+1))))&255;
            for(int t=0;available!=0;t++,available>>=1)if((available&1)!=0){
                int a=8*k+t,b=a+8;uint u=1u<<a,v=1u<<b;
                int c=Bits(m&(v-2*u))%2==0?1:-1;Add(out0,m^u^v,c*kv.Value);
            }
        }
        return out0;
    }
    static Dictionary<uint,int> Beta(uint m){
        var v=new Dictionary<uint,int>{{m,1}};var out0=new Dictionary<uint,int>();
        var a=Lower(v,0);var b=Lower(v,1);var ab=Lower(a,1);
        var xs=new[]{Lower(ab,2),Lower(Lower(b,0),2),Lower(Lower(a,0),1),Lower(ab,0)};
        for(int i=0;i<4;i++)foreach(var kv in xs[i])Add(out0,kv.Key,kv.Value*Coeff[i]);
        return out0;
    }
    static int Main(string[] args){
        for(int i=1;i<65536;i++)Pop[i]=Pop[i>>1]+(i&1);
        var rd=new BinaryReader(Console.OpenStandardInput());var wr=new BinaryWriter(Console.OpenStandardOutput());
        int stride=rd.ReadInt32(),nf=rd.ReadInt32();var terms=new List<int[]>();
        for(int j=0;j<nf;j++){
            int n=rd.ReadInt32();
            for(int z=0;z<n;z++){int u=rd.ReadInt32(),v=rd.ReadInt32(),c=rd.ReadInt32();terms.Add(new[]{j,u,v+24,c});terms.Add(new[]{j,u+8,v+16,c});}
        }
        int count=rd.ReadInt32();wr.Write(count);
        for(int i=0;i<count;i++){
            uint m=rd.ReadUInt32();var res=new Dictionary<ulong,int>();
            foreach(var kv in Beta(m)){
                if(kv.Value==0)continue;uint z=kv.Key;
                foreach(var t in terms){
                    uint a=1u<<t[1],b=1u<<t[2];if((z&a)==0||(z&b)==0)continue;
                    uint dest=z^a^b;if((unchecked(dest*2654435761u)%(uint)stride)!=0)continue;
                    int p=(Bits(z&(a-1))+Bits(z&(b-1)))%2==0?1:-1;
                    Add64(res,((ulong)t[0]<<32)|dest,p*t[3]*kv.Value);
                }
            }
            int used=0;foreach(var kv in res)if(kv.Value!=0)used++;
            wr.Write(used);foreach(var kv in res)if(kv.Value!=0){wr.Write((uint)kv.Key);wr.Write((int)(kv.Key>>32));wr.Write(kv.Value);}
        }
        wr.Flush();return 0;
    }
}
