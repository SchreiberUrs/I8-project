using System;
using System.IO;
class CubicLabelGrid {
    static int prime;
    static int[] inverse;
    static int Read(BinaryReader rd){return rd.ReadInt32();}
    static int Mod(long x){int r=(int)(x%prime);return r<0?r+prime:r;}
    static int Det(int[] m) {
        long ans=1;
        for(int k=0;k<9;k++){
            int i=k;
            while(i<9 && m[9*i+k]==0)i++;
            if(i==9)return 0;
            if(i!=k){
                for(int j=k;j<9;j++){int tmp=m[9*i+j];m[9*i+j]=m[9*k+j];m[9*k+j]=tmp;}
                ans=-ans;
            }
            int p=m[9*k+k];ans=ans*p%prime;
            for(i=k+1;i<9;i++){
                if(m[9*i+k]==0)continue;
                long f=(long)m[9*i+k]*inverse[p]%prime;
                for(int j=k+1;j<9;j++)m[9*i+j]=Mod(m[9*i+j]-f*m[9*k+j]);
            }
        }
        return Mod(ans);
    }
    static int Main(){
        var rd=new BinaryReader(Console.OpenStandardInput());var wr=new BinaryWriter(Console.OpenStandardOutput());
        prime=Read(rd);inverse=new int[prime];inverse[1]=1;
        for(int i=2;i<prime;i++)inverse[i]=Mod(-(long)(prime/i)*inverse[prime%i]);
        int h=Read(rd),nt=Read(rd),count=Read(rd);int[,] terms=new int[nt,10];
        for(int i=0;i<nt;i++)for(int j=0;j<10;j++)terms[i,j]=Read(rd);
        int[] hard=new int[18],w=new int[9];for(int j=0;j<18;j++)hard[j]=Read(rd);for(int j=0;j<9;j++)w[j]=Read(rd);
        int nf=h+2,nq=nf*(nf+1)/2;int[] v=new int[9*nf],q=new int[9*nq],m=new int[81];Array.Copy(hard,v,18);
        wr.Write(count);
        for(int z=0;z<count;z++){
            for(int j=18;j<v.Length;j++)v[j]=Read(rd);
            int p=0;
            for(int i=0;i<nf;i++)for(int j=i;j<nf;j++)for(int k=0;k<9;k++)q[p++]=(int)((long)v[9*i+k]*v[9*j+k]%prime);
            long sum=0;
            for(int t=0;t<nt;t++){
                for(int i=0;i<8;i++)Array.Copy(q,9*terms[t,i],m,9*i,9);
                for(int k=0;k<9;k++)m[72+k]=(int)((long)q[9*terms[t,8]+k]*w[k]%prime);
                sum+=(long)terms[t,9]*Det(m);
            }
            wr.Write(Mod(sum));
        }
        wr.Flush();return 0;
    }
}
