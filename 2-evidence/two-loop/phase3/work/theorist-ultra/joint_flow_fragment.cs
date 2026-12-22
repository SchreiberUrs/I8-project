    // Hexagons on a parity sublattice. The six tight extrema are those of x,y,x+y.
    static long Pack(int lx,int ux,int ly,int uy,int ls,int us){
        return ((long)(64+lx))|((long)(64+ux)<<8)|((long)(64+ly)<<16)|
            ((long)(64+uy)<<24)|((long)(64+ls)<<32)|((long)(64+us)<<40);
    }
    static readonly long origin=Pack(0,0,0,0,0,0);
    static bool Closes(long p){
        return (p&255)<=64 && ((p>>8)&255)>=64 && ((p>>16)&255)<=64 &&
            ((p>>24)&255)>=64 && ((p>>32)&255)<=64 && ((p>>40)&255)>=64;
    }
    static void Inc<K>(Dictionary<K,long> t,K k0,long v){long z;t.TryGetValue(k0,out z);t[k0]=z+v;}
    static long Bounds(int a,int b,ulong matrix){
        int lx=10,ux=-10,ly=10,uy=-10,ls=10,us=-10;
        for(int i=0;i<W[a].Length;i++)for(int j=0;j<W[b].Length;j++)if((matrix&(1UL<<(5*i+j)))!=0){
            int x=W[a][i][0],y=W[b][j][0];
            lx=Math.Min(lx,x);ux=Math.Max(ux,x);ly=Math.Min(ly,y);uy=Math.Max(uy,y);
            ls=Math.Min(ls,x+y);us=Math.Max(us,x+y);
        }
        if(lx>ux)throw new Exception("empty path");
        for(int i=0;i<W[a].Length;i++)for(int j=0;j<W[b].Length;j++){
            int x=W[a][i][0],y=W[b][j][0];bool real=(matrix&(1UL<<(5*i+j)))!=0;
            if(real!=(lx<=x&&x<=ux&&ly<=y&&y<=uy&&ls<=x+y&&x+y<=us))throw new Exception("path polygon has hole");
        }
        return Pack(lx,ux,ly,uy,ls,us);
    }
    static ulong Compose(ulong matrix,Transfer t){
        ulong result=0;
        for(int i=0;matrix!=0;i++,matrix>>=5)result|=t.Map(matrix&31)<<(5*i);
        return result;
    }
    static Dictionary<long,long>[,,] allPaths;
    static void PathHulls(int start,int end,long[][][] refp){
        for(int a=start;a<end;a++){
            var mem=new Dictionary<ulong,long>[N,end];ulong initial=0;
            for(int i=0;i<W[a].Length;i++)for(int j=0;j<W[a].Length;j++)
                if(Fits(W[a][i][0]+W[a][j][0],0,0,(a==2||a==4)?1:0))initial|=1UL<<(5*i+j);
            mem[0,a]=new Dictionary<ulong,long>{{initial,1}};
            var boundsMemo=new Dictionary<ulong,long>[end];for(int b=start;b<end;b++)boundsMemo[b]=new Dictionary<ulong,long>();
            for(int used=0;used<N;used++)for(int cur=start;cur<end;cur++){
                var src=mem[used,cur];if(src==null){if(refp[a-start][cur-start][used]!=0)throw new Exception("lost path");continue;}
                var vals=new Dictionary<long,long>();long count=0;
                foreach(var entry in src){
                    long p;if(!boundsMemo[cur].TryGetValue(entry.Key,out p)){p=Bounds(a,cur,entry.Key);boundsMemo[cur][entry.Key]=p;}
                    Inc(vals,p,entry.Value);count+=entry.Value;
                }
                if(count!=refp[a-start][cur-start][used]||count!=refp[cur-start][a-start][used])throw new Exception("path count");
                allPaths[a,cur,used]=vals;
                for(int rem=full^used,m=rem;m!=0;m=(m-1)&rem)for(int b=start;b<end;b++){
                    var tr0=edge[cur,b,m];if(tr0==null)continue;
                    var dest=mem[used|m,b];
                    foreach(var e in src){
                        ulong v=Compose(e.Key,tr0);if(v==0)continue;
                        if(dest==null){dest=new Dictionary<ulong,long>();mem[used|m,b]=dest;}Inc(dest,v,e.Value);
                    }
                }
                mem[used,cur]=null;
            }
        }
    }
    static long OneEnd(int a,int b,int c,int m,bool fp,bool left){
        int d,x=fp?(left?3+c:3+b):a,y=fp?(left?3+b:3+c):b,z=fp?a:c;
        if(!Local(x,y,z,m,out d))throw new Exception("missing cubic");
        int l=q[m,0]-2*d,u=q[m,0]+2*d;
        return left?Pack(0,0,l,u,l,u):Pack(l,u,0,0,l,u);
    }
    static Dictionary<long,long>[,] StartEnd(long[][] A,int g,bool fp,bool left){
        var arr=new Dictionary<long,long>[A.Length,N];
        for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
            int ix=Index(a,b,c,g);var mask=A[left&&fp?Index(a,c,b,g):ix];
            for(int m=0;m<N;m++)if(mask[m]!=0)arr[ix,m]=new Dictionary<long,long>{{OneEnd(a,b,c,m,fp,left),1}};
        }
        return arr;
    }
    static Dictionary<long,long>[,] FoldPath(Dictionary<long,long>[,] old,int leg,int g,bool fp,bool fromLeft){
        var arr=new Dictionary<long,long>[3*g*g,N];var dims=new[]{3,g,g};int shift=fp&&leg>0?3:0;
        for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
            var ix=new[]{a,b,c};int dest=ix[leg],o=Index(a,b,c,g);
            for(int j=0;j<dims[leg];j++){
                ix[leg]=j;int prev=Index(ix[0],ix[1],ix[2],g);
                int first=shift+(fromLeft?dest:j),last=shift+(fromLeft?j:dest);
                for(int i=0;i<N;i++){
                    var u=old[prev,i];if(u==null)continue;
                    for(int cx=full^i,m=cx;;m=(m-1)&cx){
                        var v=allPaths[first,last,m];
                        if(v!=null){
                            var d=arr[o,i|m];if(d==null){d=new Dictionary<long,long>();arr[o,i|m]=d;}
                            foreach(var x in u)foreach(var y in v)Inc(d,x.Key+y.Key-origin,x.Value*y.Value);
                        }
                        if(m==0)break;
                    }
                }
            }
        }
        return arr;
    }
    static long OneLongLoss(long[][] A,int g,bool fp){
        long bad=0;var dims=new[]{3,g,g};
        for(int a=0;a<3;a++)for(int b=0;b<g;b++)for(int c=0;c<g;c++){
            int oi=Index(a,b,c,g);if(A[oi][0]==0)continue;
            long right=OneEnd(a,b,c,0,fp,false);
            for(int leg=0;leg<3;leg++)for(int j=0;j<dims[leg];j++){
                int[] left=new[]{a,b,c},orig=new[]{a,b,c};left[leg]=j;
                if(A[fp?Index(left[0],left[2],left[1],g):Index(left[0],left[1],left[2],g)][0]==0)continue;
                long basePoly=right+OneEnd(left[0],left[1],left[2],0,fp,true)-origin;
                Dictionary<long,long> path=null;
                for(int i=0;i<3;i++){
                    int shift=fp&&i>0?3:0;var v=allPaths[shift+orig[i],shift+left[i],i==leg?full:0];
                    if(i==leg)path=v;
                    else{if(v==null||v.Count!=1||v.First().Value!=1)throw new Exception("empty leg");basePoly+=v.First().Key-origin;}
                }
                if(path!=null)foreach(var e in path)if(!Closes(basePoly+e.Key-origin))bad+=e.Value;
            }
        }
        return bad;
    }
    static long[] JointCount(long[][] A,int g,bool fp,long original){
        var right=FoldPath(FoldPath(StartEnd(A,g,fp,false),0,g,fp,false),1,g,fp,false);
        var left=FoldPath(StartEnd(A,g,fp,true),2,g,fp,true);
        long total=0,bad=0;
        for(int ix=0;ix<3*g*g;ix++)for(int m=0;m<N;m++){
            var a=right[ix,m];var b=left[ix,full^m];if(a==null||b==null)continue;
            foreach(var u in a)foreach(var v in b){
                long n0=u.Value*v.Value;total+=n0;if(!Closes(u.Key+v.Key-origin))bad+=n0;
            }
        }
        if(total!=original)throw new Exception("uncut count "+total+" != "+original);
        long single=OneLongLoss(A,g,fp);if(single>bad)throw new Exception("single leg loss");return new[]{bad,single};
    }
    static long[] JointCuts(long[][] C,long[][] G,long[][][] P,long[][][] F,long p,long f){
        allPaths=new Dictionary<long,long>[5,5,N];PathHulls(0,3,P);PathHulls(3,5,F);
        var a=JointCount(C,3,false,p);var b=JointCount(G,2,true,f);
        return new[]{a[0],b[0],a[1],b[1]};
    }
