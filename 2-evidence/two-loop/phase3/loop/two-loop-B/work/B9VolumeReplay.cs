using System;
using System.IO;
using System.Linq;
using System.Collections.Generic;

// Independent signed compound matrix, using recursion on sorted sets of dropped columns.
class VolumeReplay {
    const int P=1009,N=362880,M=9,E=81;
    static int[,] choose=new int[37,8];
    static int[] opposite=new int[81];static int[,] pl=new int[36,6];
    static int[] signedId=new int[81];static int[] triple=new int[81*81*81];
    static int[] mask1=new int[7141],mask2=new int[7141];static int[,] abc=new int[7141,3];
    static short[] six;static int[][] slots=new int[81][];static int[][] perms;
    static int[] pop=new int[4096];static int[,,] kr=new int[3,7,4096];
    static int Mod(long z){return (int)((z%P+P)%P);}
    static int Det(int[,] A){
        int n=A.GetLength(0);if(n==1)return A[0,0];int t=0;
        for(int j=0;j<n;j++){
            var B=new int[n-1,n-1];for(int i=1;i<n;i++)for(int k=0,u=0;k<n;k++)if(k!=j)B[i-1,u++]=A[i,k];
            t=Mod(t+(j%2==0?1:-1)*(long)A[0,j]*Det(B));
        }
        return t;
    }
    static int[] Ints(BinaryReader f,int n){int[] x=new int[n];for(int i=0;i<n;i++)x[i]=f.ReadInt32();return x;}
    static void BuildSix(int[][] h){
        for(int i=0;i<=36;i++){choose[i,0]=1;for(int j=1;j<=Math.Min(i,7);j++)choose[i,j]=(j==i)?1:choose[i-1,j-1]+choose[i-1,j];}
        int nb=0;for(int i=0;i<9;i++)for(int j=i+1;j<9;j++){
            signedId[i*9+j]=nb+1;signedId[j*9+i]=-nb-1;int k=0;
            for(int a=0;a<4;a++)for(int b=a+1;b<4;b++){pl[nb,k++]=Mod((long)h[i][a]*h[j][b]-(long)h[i][b]*h[j][a]);}nb++;
        }
        for(int x=1;x<4096;x++)pop[x]=pop[x>>1]+(x&1);
        for(int a=0;a<3;a++)for(int off=0;off<7;off++)for(int x=0;x<4096;x++){
            int j=off;for(int i=0;i<12;i++)if((x&(1<<i))!=0){j++;if(j<=6)kr[a,off,x]+=choose[a*12+i,j];}
        }
        int[][] d=new int[7][];d[0]=new int[]{1};
        for(int k=1;k<=6;k++){
            d[k]=new int[choose[36,k]];int[] I=Enumerable.Range(0,k).ToArray();
            while(true){
                int id=0;for(int i=0;i<k;i++)id+=choose[I[i],i+1];
                long sum=0;
                for(int i=0;i<k;i++){
                    int prev=0;for(int j=0,q=0;j<k;j++)if(j!=i)prev+=choose[I[j],++q];
                    sum+=(long)pl[I[i],k-1]*d[k-1][prev]*(((k-1+i)%2==0)?1:-1);
                }
                d[k][id]=Mod(sum);int t=k-1;while(t>=0&&I[t]==36-k+t)t--;
                if(t<0)break;I[t]++;for(int j=t+1;j<k;j++)I[j]=I[j-1]+1;
            }
        }
        int nt=0;
        for(int i=0;i<36;i++)for(int j=i+1;j<36;j++)for(int k=j+1;k<36;k++){
            ++nt;abc[nt,0]=i;abc[nt,1]=j;abc[nt,2]=k;ulong m=(1UL<<i)|(1UL<<j)|(1UL<<k);
            mask1[nt]=(int)(m&0xffffffUL);mask2[nt]=(int)(m>>24);
        }
        var ids=new Dictionary<ulong,int>();for(int i=1;i<=nt;i++)ids[(uint)mask1[i]|((ulong)(uint)mask2[i]<<24)]=i;
        for(int a=0;a<E;a++)for(int b=0;b<E;b++)for(int c=0;c<E;c++){
            int aa=signedId[a],bb=signedId[b],cc=signedId[c];int i=Math.Abs(aa)-1,j=Math.Abs(bb)-1,k=Math.Abs(cc)-1;
            if(i<0||j<0||k<0||i==j||j==k||k==i)continue;
            int sg=Math.Sign(aa)*Math.Sign(bb)*Math.Sign(cc);
            if((i>j)^(j>k)^(i>k))sg=-sg;
            triple[(a*E+b)*E+c]=sg*ids[(1UL<<i)|(1UL<<j)|(1UL<<k)];
        }
        six=new short[nt*nt];for(int i=1;i<=nt;i++)for(int j=i+1;j<=nt;j++){
            int a=mask1[i],b=mask1[j],c=mask2[i],e=mask2[j];if(((a&b)|(c&e))!=0)continue;
            int t=0;for(int u=0;u<3;u++)for(int v=0;v<3;v++)if(abc[i,u]>abc[j,v])t++;
            int s=(a|b)&4095,vx=(a|b)>>12,w=c|e;
            int idx=kr[0,0,s]+kr[1,pop[s],vx]+kr[2,pop[s]+pop[vx],w];
            int z=d[6][idx];if(z>P/2)z-=P;if((t&1)!=0)z=-z;
            six[(i-1)*nt+j-1]=(short)z;six[(j-1)*nt+i-1]=(short)(-z);
        }
    }
    static void AllOrders(){
        var cur=Enumerable.Range(0,9).Reverse().ToArray();perms=new int[N][];
        for(int n=0;n<N;n++){
            perms[n]=(int[])cur.Clone();int k=7;while(k>=0&&cur[k]<cur[k+1])k--;
            if(k<0)break;int j=8;while(cur[k]<cur[j])j--;
            int t=cur[k];cur[k]=cur[j];cur[j]=t;Array.Reverse(cur,k+1,8-k);
        }
        for(int i=0;i<9;i++)for(int j=0;j<9;j++){
            int s=i*9+j;slots[s]=new int[N];for(int z=0;z<N;z++)slots[s][z]=perms[z][i]*9+perms[z][j];
        }
    }
    static Dictionary<int,short[]> triCache=new Dictionary<int,short[]>();
    static short[] Moved(int[] ed,int i,int j,int k){
        int a=ed[i],b=ed[j],c=ed[k],key=(a*E+b)*E+c;short[] res;
        if(triCache.TryGetValue(key,out res))return res;
        res=new short[N];int[] A=slots[a],B=slots[b],C=slots[c];
        for(int n=0;n<N;n++)res[n]=(short)triple[(A[n]*E+B[n])*E+C[n]];
        if(triCache.Count>=130)triCache.Clear();triCache[key]=res;return res;
    }
    static void Main(string[] args){
        using(var f=new BinaryReader(File.OpenRead(args[0])))
        using(var outp=new BinaryWriter(File.Create(args[2]))){
            var h=new int[9][];for(int i=0;i<9;i++)h[i]=Ints(f,4);
            var c=Ints(f,9);int q=f.ReadInt32();int[][] X=new int[81][];
            for(int i=0;i<81;i++)X[i]=Ints(f,q);
            var G=File.ReadLines(args[1]).Select(z=>z.Split(' ').Select(int.Parse).ToArray()).ToArray();
            BuildSix(h);AllOrders();int[] D=new int[6561];
            for(int i=0;i<9;i++)for(int j=0;j<9;j++)for(int k=0;k<9;k++)for(int l=0;l<9;l++){
                if(i==j||i==k||i==l||j==k||j==l||k==l)continue;
                int[] which={i,j,k,l};int[,] m=new int[4,4];for(int a=0;a<4;a++)for(int b=0;b<4;b++)m[a,b]=h[which[a]][b];
                D[((i*9+j)*9+k)*9+l]=Det(m);
            }
            int[] height=new int[N];for(int n=0;n<N;n++){
                var p=perms[n];int val=0;for(int i=0;i<5;i++){
                    int u=0;for(int j=0;j<5;j++)if(i!=j)u=u*9+p[j];
                    val+=((i%2==0)?1:-1)*c[p[i]]*D[u];
                }
                height[n]=Mod(val);
            }
            outp.Write(G.Length);outp.Write(q*(q-1)/2);
            for(int gi=0;gi<G.Length;gi++){
                var g=G[gi];int nd=g[0],nv=8-nd*2;int[] e=new int[8],coef=new int[N];long[] S=new long[81*81];
                for(int j=0;j<nv;j++)e[j]=g[5+2*j]*9+g[6+2*j];
                for(int n=0;n<N;n++){var p=perms[n];coef[n]=height[n]*D[((p[g[1]]*9+p[g[2]])*9+p[g[3]])*9+p[g[4]]]%P;}
                for(int bits=(1<<nd)-1;bits>=0;bits--){
                    for(int j=nd-1;j>=0;j--){int off=5+2*nv+3*j,bit=(bits>>j)&1;
                        int s=g[off+bit];e[nv+2*j]=s*9+g[off+1-bit];e[nv+2*j+1]=s*9+g[off+2];}
                    for(int a=7;a>=0;a--)for(int b=a+1;b<8;b++){
                        int[] rem=Enumerable.Range(0,8).Where(j=>j!=a&&j!=b).ToArray();
                        if(rem.Select(j=>Math.Abs(signedId[e[j]])).Distinct().Count()!=6||e[a]==e[b])continue;
                        // Reverse both triples and interchange them (odd total parity).
                        var u=Moved(e,rem[5],rem[4],rem[3]);var v=Moved(e,rem[2],rem[1],rem[0]);
                        int sg=((a+b)%2==1)?-1:1;var A=slots[e[a]];var B=slots[e[b]];
                        for(int n=0;n<N;n++){int i=u[n],j=v[n];if(i==0||j==0)continue;
                            int z=six[(Math.Abs(i)-1)*7140+Math.Abs(j)-1];
                            if((i<0)^(j<0))z=-z;S[B[n]*81+A[n]]+=(long)sg*z*coef[n];}
                    }
                }
                for(int k=0;k<S.Length;k++)S[k]=Mod(S[k]);
                for(int a=0;a<q;a++)for(int b=a+1;b<q;b++){
                    long v=0;for(int i=0;i<81;i++)for(int j=0;j<81;j++)
                       v+=S[j*81+i]*((long)X[i][a]*X[j][b]-(long)X[i][b]*X[j][a]);
                    outp.Write((ushort)Mod(v));
                }
                if((gi+1)%20==0){outp.Flush();Console.WriteLine("replayed "+(gi+1));}
            }
        }
    }
}

