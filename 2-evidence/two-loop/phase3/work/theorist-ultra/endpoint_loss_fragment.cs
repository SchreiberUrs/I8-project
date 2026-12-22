    // bins[sign,start species,end species][minimum signed end charge][used labels].
    static Dictionary<int,long[]>[,,] bins;
    static long[] Row(Dictionary<int,long[]> map,int key){
        long[] r;if(!map.TryGetValue(key,out r)){r=new long[N];map[key]=r;}return r;
    }
    static void Bucket(int a,int b,int used,Dictionary<ulong,long> masks){
        for(int si=0;si<2;si++){
            if(bins[si,a,b]==null)bins[si,a,b]=new Dictionary<int,long[]>();
            int sign=si==0?1:-1;
            foreach(var entry in masks){
                int lo=16;
                for(int i=0;i<W[b].Length;i++)if((entry.Key&(1UL<<i))!=0)lo=Math.Min(lo,sign*W[b][i][0]);
                if(lo==16)throw new Exception("empty terminal support");
                Row(bins[si,a,b],lo)[used]+=entry.Value;
            }
        }
    }
    static void ConAdd(long[] a,long[] b,long[] r){
        for(int i=0;i<N;i++){
            long u=a[i];if(u==0)continue;
            int cx=full^i,j=cx;
            while(true){r[i|j]+=u*b[j];if(j==0)break;j=(j-1)&cx;}
        }
    }
    static long[] DirectedCut(long[][] A,int g,bool fp,int si,long uncut){
        int sign=si==0?1:-1;
        var T=new Dictionary<int,long[]>[A.Length];
        for(int ix=0;ix<A.Length;ix++){
            T[ix]=new Dictionary<int,long[]>();
            var marks=(long[])A[ix].Clone();marks[0]=0;T[ix][0]=marks;
            if(A[ix][0]!=0){var zero=Row(T[ix],32);zero[0]=1;}
        }
        var dims=new[]{3,g,g};
        for(int leg=0;leg<3;leg++){
            var V=new Dictionary<int,long[]>[T.Length];int shift=fp&&leg>0?3:0;
            for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
                var ix=new[]{a,b,c};int dest=ix[leg];var res=new Dictionary<int,long[]>();V[Index(a,b,c,g)]=res;
                for(int j=0;j<dims[leg];j++){
                    ix[leg]=j;var prev=T[Index(ix[0],ix[1],ix[2],g)];var group=bins[si,j+shift,dest+shift];
                    if(group==null)continue;
                    foreach(var u in prev)foreach(var v in group)ConAdd(u.Value,v.Value,Row(res,u.Key+v.Key));
                }
            }
            T=V;
        }
        long total=0,lost=0,only=0;
        for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
            var M=A[fp?Index(a,c,b,g):Index(a,b,c,g)];var res=T[Index(a,b,c,g)];
            int x=fp?3+c:a,y=fp?3+b:b,z=fp?a:c;
            for(int m=0;m<N;m++)if(M[m]!=0){
                int d;if(!Local(x,y,z,m,out d))throw new Exception("endpoint");
                foreach(var v in res){
                    long count=v.Value[full^m];total+=count;
                    bool empty=v.Key>16;int lower=v.Key-(empty?32:0);
                    if(m!=0&&sign*q[m,0]+lower>2*d){lost+=count;if(empty)only+=count;}
                }
            }
        }
        if(total!=uncut)throw new Exception("orientation "+total+" expected "+uncut);
        return new[]{lost,only};
    }
    static long[] TestEndpoints(long[][] C,long[][] G,long phys,long fp){
        long[] ans=new long[4];
        for(int i=0;i<2;i++){
            var p=DirectedCut(C,3,false,i,phys);var f=DirectedCut(G,2,true,i,fp);
            ans[0]+=p[0];ans[1]+=f[0];ans[2]+=p[1];ans[3]+=f[1];
        }
        if(ans[0]+ans[2]>phys||ans[1]+ans[3]>fp)throw new Exception("inadmissible loss");
        return ans;
    }
