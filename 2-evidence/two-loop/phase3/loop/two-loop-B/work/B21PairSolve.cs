using System;
using System.IO;
using System.IO.Compression;
using System.Collections.Generic;
using System.Numerics;
using M=B21Mixed.Mat;

internal static class B21PairSolve
{
    static readonly int[] Dual={5,6,7,8,9,0,1,2,3,4,10};
    static int[][] HS=new int[66][],CS=new int[165][];
    static int[,] H=new int[11,11];static int[] CDual=new int[165],CSign=new int[165];
    static M[][] HH=new M[128][],Form=new M[128][];
    static BigInteger[] Common=new BigInteger[128];
    static int[][] Mom=new int[128][];
    static int Pop(int i){int n=0;while(i!=0){i&=i-1;n++;}return n;}
    static void Prepare(string[] a){
        B21Mixed.Load(a[0]);int k=0;var index=new Dictionary<int,int>();
        for(int i=0;i<11;i++)for(int j=i;j<11;j++){HS[k]=new[]{i,j};H[i,j]=H[j,i]=k++;}
        k=0;for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)for(int z=j+1;z<11;z++){CS[k]=new[]{i,j,z};index[(1<<i)|(1<<j)|(1<<z)]=k++;}
        for(int i=0;i<165;i++){
            int b=0,s=1;var ax=CS[i];
            for(int j=0;j<3;j++){b|=1<<Dual[ax[j]];for(int z=0;z<j;z++)if(Dual[ax[z]]>Dual[ax[j]])s=-s;}
            CDual[i]=index[b];CSign[i]=s;
        }
        using(var h=B21Mixed.Zipped(a[1]))using(var f=B21Mixed.Zipped(a[2])){
            for(int m=0;m<128;m++){
                HH[m]=new M[78];Form[m]=new M[89];BigInteger d=1;
                for(int i=0;i<78;i++){var z=B21Mixed.ReadMat(h,66);HH[m][i]=z;if(z.Count!=0)d=B21Mixed.Lcm(d,z.Den);}
                for(int i=0;i<89;i++){var z=B21Mixed.ReadMat(f,165);Form[m][i]=z;if(z.Count!=0)d=B21Mixed.Lcm(d,z.Den);}
                Common[m]=d;Mom[m]=new int[11];
                // Momentum of the two physical gravitini equals minus the seven-boson sum.
                for(int i=0;i<11;i++)Mom[m][i]=B21Mixed.Momentum[m][i]-B21Mixed.Momentum[127][i];
            }
        }
    }
    static BigInteger[] Dense(M w){var r=new BigInteger[231];foreach(var e in w.Rows[0])r[e.Col]=e.Value;return r;}
    static void Mul(M a,int ro,int co,BigInteger scale,BigInteger[] w,BigInteger[] sum,bool trans){
        if(a.Count==0||scale.IsZero)return;scale/=a.Den;
        if(trans){
            for(int i=0;i<a.Rows.Length;i++)if(!w[co+i].IsZero){
                var c=scale*w[co+i];foreach(var z in a.Rows[i])sum[ro+z.Col]+=c*z.Value;
            }
        }else{
            for(int i=0;i<a.Rows.Length;i++){
                BigInteger val=0;foreach(var z in a.Rows[i])if(!w[co+z.Col].IsZero)val+=w[co+z.Col]*z.Value;
                if(!val.IsZero)sum[ro+i]+=scale*val;
            }
        }
    }
    static void Apply(int m,int[] upper,M wave,BigInteger d,BigInteger[] total){
        if(wave.Count==0)return;
        var w=Dense(wave);var k=new int[11];for(int i=0;i<11;i++)k[i]=upper[Dual[i]];
        var norm=d/wave.Den;
        Mul(HH[m][0],0,0,norm,w,total,false);Mul(Form[m][0],66,0,norm,w,total,false);
        for(int i=0;i<11;i++)if(k[i]!=0){
            var z=norm*k[i];Mul(HH[m][i+1],0,0,z,w,total,false);
            Mul(Form[m][i+1],66,0,z,w,total,false);Mul(Form[m][i+1],0,66,-z,w,total,true);
            Mul(Form[m][12+i],66,66,z,w,total,false);
        }
        for(int q=0;q<66;q++){
            int u=k[HS[q][0]]*k[HS[q][1]];if(u!=0){
                var z=norm*u;Mul(HH[m][12+q],0,0,z,w,total,false);Mul(Form[m][23+q],66,66,z,w,total,false);
            }
        }
    }
    static BigInteger Twice(BigInteger[] r,int i,int j){return i==j?2*r[H[i,j]]:r[H[i,j]];}
    static void Ward(int m,BigInteger[] r){
        var k=Mom[m];var v=new BigInteger[11];var c=new BigInteger[121];
        for(int j=0;j<11;j++)for(int i=0;i<11;i++)v[j]+=k[Dual[i]]*Twice(r,i,j);
        for(int j=0;j<165;j++){var a=CS[j];var z=r[66+j];c[11*a[1]+a[2]]+=k[Dual[a[0]]]*z;c[11*a[0]+a[2]]-=k[Dual[a[1]]]*z;c[11*a[0]+a[1]]+=k[Dual[a[2]]]*z;}
        for(int i=0;i<v.Length;i++)if(!v[i].IsZero)throw new Exception("diffeomorphism Ward "+m+" "+i+" "+v[i]);
        for(int i=0;i<c.Length;i++)if(!c[i].IsZero)throw new Exception("three-form Ward "+m+" "+i+" "+c[i]);
    }
    static M Solve(int m,BigInteger[] r,BigInteger den,int mass){
        var v=new BigInteger[231];BigInteger tr=0;
        for(int i=0;i<11;i++)tr+=Twice(r,i,Dual[i]);
        for(int z=0;z<66;z++){int i=HS[z][0],j=HS[z][1];v[z]=-9*Twice(r,Dual[i],Dual[j])+(Dual[i]==j?tr:0);}
        for(int z=0;z<165;z++)v[66+z]=-9*CSign[z]*r[66+CDual[z]];
        var d=9*mass*den;if(d.Sign<0){d=-d;for(int i=0;i<v.Length;i++)v[i]=-v[i];}
        return B21Mixed.Pack(v,d,1,231);
    }
    static int Main(string[] a){
        try{
            Prepare(a);var waves=new M[128];var empty=B21Mixed.Pack(new BigInteger[231],1,1,231);
            using(var src=B21Mixed.Zipped(a[3]))using(var f=File.Create(a[4]))using(var w=new BinaryWriter(new GZipStream(f,CompressionLevel.Fastest)))
            using(var log=new StreamWriter(a[5])){
                for(int m=0;m<128;m++){
                    if(m%4==0)B21Mixed.Control();var source=B21Mixed.ReadMat(src,1);
                    if(m==127){B21Mixed.WriteMat(w,empty);B21Mixed.WriteMat(w,empty);break;}
                    BigInteger den=source.Den;
                    foreach(int t in B21Mixed.Subs[m])if(t!=m&&waves[t].Count!=0)den=B21Mixed.Lcm(den,Common[t^m]*waves[t].Den);
                    var r=Dense(source);var sc=den/source.Den;for(int j=0;j<231;j++)r[j]*=sc;
                    foreach(int t in B21Mixed.Subs[m])if(t!=m&&waves[t].Count!=0)Apply(m^t,Mom[t],waves[t],den,r);
                    Ward(m,r);int mass=0;for(int i=0;i<11;i++)mass+=Mom[m][i]*Mom[m][Dual[i]];
                    if((mass==0)!=(Pop(m)==6))throw new Exception("transfer "+m);
                    var current=mass==0?empty:Solve(m,r,den,mass);waves[m]=current;
                    if(mass!=0){
                        var d=B21Mixed.Lcm(den,Common[0]*current.Den);var res=new BigInteger[231];
                        for(int i=0;i<231;i++)res[i]=r[i]*(d/den);
                        Apply(0,Mom[m],current,d,res);
                        for(int i=0;i<231;i++)if(!res[i].IsZero)throw new Exception("full ungauge-fixed boson Euler "+m+" "+i+" "+res[i]);
                    }
                    var raw=B21Mixed.Pack(r,den,1,231);
                    B21Mixed.WriteMat(w,current);B21Mixed.WriteMat(w,mass==0?raw:empty);
                    log.WriteLine("{0} {1} {2} {3}",m,mass,current.Count,raw.Count);
                }
            }
            return 0;
        }catch(Exception e){Console.Error.WriteLine(e);return 1;}
    }
}
