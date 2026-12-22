using System;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Collections.Generic;

// Record both quantum-slot weights at individual nonzero polynomial coefficients.
internal static class B21WeightPairs {
    static readonly int[] Dual={5,6,7,8,9,0,1,2,3,4,10};
    static int W(int x,int y){return 64*x+y;}
    static int V(int i){return W(2*((i==4?1:0)-(i==9?1:0)),2*((i==2?1:0)-(i==7?1:0)));}
    static int Sp(int j){return W(1-2*((j>>4)&1),1-2*((j>>2)&1));}
    static readonly List<int[]> H=new List<int[]>(),C=new List<int[]>(),F=new List<int[]>();
    static int[][] w=new int[5][];static int[] q=new int[512],coord=new int[11];
    static string dir;static byte[] scratch=new byte[1024];static StreamWriter output;
    static int mask,left,right;static long checkedCoefficients;static HashSet<int> pairs=new HashSet<int>();
    static int Key(int x,int y){return (x+264)*529+y+264;}
    static void Start(int a,int b,int m){left=a;right=b;mask=m;pairs.Clear();}
    static void End(){
        var sorted=pairs.OrderBy(x=>x).ToArray();output.WriteLine("3 "+mask+" "+left+" "+right+(sorted.Length==0?"":" "+string.Join(" ",sorted)));
    }
    static void Check(int x,int y,int momentum){
        int t=q[mask]+x+y;
        if(t!=momentum && t!= -momentum)throw new Exception("charge mismatch m="+mask+" fields="+left+","+right+" weights="+x+","+y+" background="+q[mask]+" monomial="+momentum);
        pairs.Add(Key(x,y));checkedCoefficients++;
    }
    static BinaryReader Open(string name){return new BinaryReader(new BufferedStream(new GZipStream(File.OpenRead(Path.Combine(dir,"B21-"+name+".bin.gz")),CompressionMode.Decompress),1048576));}
    static void SkipInteger(BinaryReader r){
        int n=r.ReadInt32();if(n<1||n>scratch.Length)throw new InvalidDataException("integer size "+n);
        int off=0;while(off<n){int k=r.Read(scratch,off,n-off);if(k==0)throw new EndOfStreamException();off+=k;}
    }
    static void Matrix(BinaryReader r,int rows,Action<int,int> add){
        SkipInteger(r);
        for(int i=0;i<rows;i++){int n=r.ReadInt32();for(int k=0;k<n;k++){int col=r.ReadInt32();SkipInteger(r);if(add!=null)add(i,col);}}
    }
    static void Finish(BinaryReader r){if(r.BaseStream.ReadByte()!=-1)throw new InvalidDataException("trailing matrix");}
    static void Standard(BinaryReader r,int a,int b,int mom){var x=w[a];var y=w[b];Matrix(r,x.Length,(i,j)=>Check(x[i],y[j],mom));}
    static void HH(string name,int count,int offs){
        using(var r=Open(name))for(int m=0;m<count;m++){
            Start(0,0,offs|m);Standard(r,0,0,0);
            foreach(int v in coord)Standard(r,0,0,v);
            foreach(var h in H)Standard(r,0,0,coord[h[0]]+coord[h[1]]);
            End();if(m+1==count)Finish(r);
        }
    }
    static void Forms(string name,int offs){
        using(var r=Open(name))for(int m=0;m<128;m++){
            Start(1,0,offs|m);Standard(r,1,0,0);foreach(int v in coord)Standard(r,1,0,v);End();
            Start(1,1,offs|m);foreach(int v in coord)Standard(r,1,1,v);foreach(var h in H)Standard(r,1,1,coord[h[0]]+coord[h[1]]);End();
            if(m==127)Finish(r);
        }
    }
    static void OddMetric(){
        using(var r=Open("metric-spin-Hessian"))for(int m=0;m<128;m++)for(int l=0;l<2;l++){
            Start(2,0,(128<<l)|m);Standard(r,2,0,0);foreach(int v in coord)Standard(r,2,0,v);End();if(m==127&&l==1)Finish(r);
        }
    }
    static void OddForm(){
        using(var r=Open("mixed-switches"))for(int l=0;l<2;l++)for(int m=0;m<128;m++){
            Start(1,2,(128<<l)|m);
            Matrix(r,330,(i,j)=>{
                int wf=0;foreach(var a in F[i])wf+=coord[a];int spin=w[2][j];
                if(q[mask]+wf+spin!=0)throw new Exception("four-form Pauli weight "+mask+" "+wf+" "+spin);
                foreach(var a in F[i])Check(wf-coord[a],spin,coord[a]);
            });
            End();if(m==127&&l==1)Finish(r);
        }
    }
    static void RS(){
        using(var r=Open("affine-spin"))for(int m=0;m<128;m++){
            Start(2,2,m);Standard(r,2,2,0);
            Matrix(r,165*32,(i,j)=>{
                int s=i%32;var t=C[i/32];
                for(int p=0;p<3;p++){
                    int a=t[(p+1)%3],b=t[(p+2)%3],mom=coord[t[p]];
                    Check(w[2][32*a+s],w[2][32*b+j],mom);Check(w[2][32*b+s],w[2][32*a+j],mom);
                }
            });
            End();if(m==127)Finish(r);
        }
    }
    static void Ghost(){
        using(var r=Open("ghost-operators-cjs"))for(int m=0;m<128;m++){
            Matrix(r,352,null);
            Start(4,4,m);Matrix(r,32,(i,j)=>Check(-w[4][i],w[4][j],0));End();
            Start(3,3,m);Matrix(r,11,(i,j)=>Check(-w[3][i],w[3][j],0));
            foreach(var v in coord)Matrix(r,11,(i,j)=>Check(-w[3][i],w[3][j],v));End();if(m==127)Finish(r);
        }
    }
    static void Main(string[] args){
        dir=args[0];var tags=args[2].Split(',');
        for(int i=0;i<11;i++){coord[i]=V(i);for(int j=i;j<11;j++)H.Add(new[]{i,j});
            for(int j=i+1;j<11;j++)for(int l=j+1;l<11;l++){C.Add(new[]{i,j,l});for(int s=l+1;s<11;s++)F.Add(new[]{i,j,l,s});}}
        w[0]=H.Select(h=>-h.Sum(i=>coord[i])).ToArray();w[1]=C.Select(c=>-c.Sum(i=>coord[i])).ToArray();
        w[2]=Enumerable.Range(0,352).Select(i=>coord[i/32]+Sp(i%32)).ToArray();
        w[3]=coord;w[4]=Enumerable.Range(0,32).Select(Sp).ToArray();
        int[] x={4,-4,0,0,0,-2,-2,-1,1},y={0,0,0,0,0,2,-2,1,-1};
        for(int m=1;m<512;m++){for(int i=0;i<9;i++)if((m&(1<<i))!=0)q[m]+=W(x[i],y[i]);}
        using(output=new StreamWriter(args[1])){
            foreach(var tag in tags){
                var tick=DateTime.UtcNow;
                if(tag=="HH")HH("full-HH",128,0);else if(tag=="HHp")HH("paired-HH",32,384);
                else if(tag=="form")Forms("full-form-blocks",0);else if(tag=="formp")Forms("pair-form-blocks",384);
                else if(tag=="SH")OddMetric();else if(tag=="SC")OddForm();else if(tag=="RS")RS();else if(tag=="ghost")Ghost();else throw new Exception(tag);
                Console.WriteLine(tag+" "+checkedCoefficients+" "+(DateTime.UtcNow-tick).TotalSeconds.ToString("F2"));
            }
        }
    }
}

