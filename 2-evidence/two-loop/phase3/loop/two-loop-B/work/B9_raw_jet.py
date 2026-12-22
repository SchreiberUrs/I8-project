"""Build common, positive, tilt-invariant two-forms and test their global hard constraints."""
from B9_positive_jet_space import np,W,sha256,json,sign,count
from B9_trace_char import fmpz_mat
from itertools import combinations,permutations
from random import Random
from collections import Counter
from pathlib import Path
from time import monotonic
from functools import cache
import struct,subprocess,os,sys
from flint import nmod_mat
P=1009;root=W/'B9-mixed-native'
def pivot(N):
    r,k=N.rref();ix=[next(j for j in range(r.ncols()) if r[i,j]) for i in range(k)]
    return r,ix
def null(N):
    R,ix=pivot(N);m=N.ncols();fr=[j for j in range(m) if j not in ix]
    out=np.zeros((m,len(fr)),dtype=np.int64)
    for a,i in enumerate(fr):
        out[i,a]=1
        for j,k in enumerate(ix):out[k,a]=-int(R[j,i])%P
    return out
def nm(x):return nmod_mat(np.asarray(x).tolist(),P)
def edge_key(q,m):
    t=0
    for a in q:t=m*t+a
    return t
def dettab(h,k,m):
    tab=np.zeros(m**k,np.int32)
    for I in combinations(range(m),k):
        v=int(fmpz_mat([h[i] for i in I]).det())%P
        for p in permutations(range(k)):
            x=v*sign(p)%P
            tab[edge_key([I[i] for i in p],m)]=x if x<=P//2 else x-P
    return tab
@cache
def edges(m):return tuple(combinations(range(m),4))
class Frame:
    def __init__(self,m,seed):
        rng=Random(seed);h=[tuple(rng.randrange(-48,49) for j in range(4)) for i in range(m-1)]
        h.append(tuple(-sum(v) for v in zip(*h)));cs=[rng.randrange(-48,49) for _ in range(m-1)];cs.append(-sum(cs))
        self.H=h;self.c=cs;d4=dettab(h,4,m);d5=dettab([z+(c,) for z,c in zip(h,cs)],5,m)
        eq=np.zeros((m+4,4*m),dtype=np.int64)
        for i,row in enumerate(h):
            eq[i,4*i:4*i+4]=row;eq[m:,4*i:4*i+4]=np.eye(4,dtype=np.int64)
        ker=null(nm(eq));n=ker.shape[1];assert n==3*m-4
        self.n=n;self.k=ker
        X=np.einsum('ijt,kj->ikt',ker.reshape(m,4,n),np.asarray(h))%P
        b=root/f'B9-Jet-{m}-{seed}.bin';self.b=b
        with b.open('wb') as f:
            f.write(struct.pack('<3i',m,n,len(edges(m))))
            for dat in (d4,d5,X,np.array(edges(m))):f.write(np.asarray(dat,dtype='<i4').tobytes())
        R,js=pivot(nm(ker.T));ii=nm(ker[js]).inv()
        self.rot=[];U=np.eye(4,dtype=np.int64)
        for a,b in combinations(range(4),2):
            v=np.zeros((m,4),dtype=np.int64)
            for i,hh in enumerate(h):v[i,a]=hh[b];v[i,b]=-hh[a]
            coeff=ii*nm(v.reshape(-1,1)[js])
            self.rot.append([int(x) for x in coeff.entries()])
            assert not np.any((ker@self.rot[-1]-v.reshape(-1))%P)
        self.rot=np.asarray(self.rot)
        # Any dual basis of raw covector representatives gives the four Gamma rows on horizontal sections.
        dual=np.zeros((4*m,n),dtype=np.int64);dual[js,:]=np.array(ii.tolist(),dtype=np.int64).T
        assert np.array_equal(dual.T@ker%P,np.eye(n,dtype=np.int64))
        y=dual.reshape(m,4,n);self.gamma=np.zeros((4,n,n),np.int64)
        for a,b,c,d in permutations(range(4)):
            self.gamma[b]+=sign((a,b,c,d))*(y[:,c,:]*np.array(h)[:,a,None]).T@y[:,d,:]
        self.gamma%=P
    def run(self,exe,gfile,tag):
        result=root/(tag+'-'+self.b.stem+'.bin')
        subprocess.run([exe,self.b,gfile,result],cwd=root,check=True,env=environment())
        raw=result.read_bytes();n,k=struct.unpack('<2i',raw[:8])
        assert len(raw)==8+2*n*k
        return np.frombuffer(raw[8:],dtype='<u2').reshape(n,k).astype(np.int64)
    def constraints(self,rows):
        n=self.n;a,b=np.triu_indices(n,1);t=np.zeros((len(rows),n,n),np.int64)
        t[:,a,b]=rows;t[:,b,a]=-rows
        hard=(self.rot@t%P).reshape(len(rows),-1)
        shear=rows@self.gamma[:,a,b].T%P
        return hard,shear
def environment():return dict(os.environ,TMP=str(root),TEMP=str(root))
def binary():
    root.mkdir(exist_ok=True);code=W/'B9RawJet.cs';exe=root/'B9RawJet.exe'
    if not exe.is_file() or exe.stat().st_mtime<code.stat().st_mtime:
        cc=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
        subprocess.run([cc,'/nologo','/optimize+','/out:'+str(exe),str(code)],cwd=root,env=environment(),check=True)
    return exe
def make(m,size,seed):
    rng=Random(seed);d=(m-5);ordered={v:i for i,v in enumerate(edges(m))}
    G=[];seen=set()
    while len(G)<size:
        j,k,l,u=rng.choices(range(m),k=4)
        if rng.randrange(5)==0:l=j
        if j==k or l==u or (j,k)==(l,u):continue
        minD=[2-int(j==l==i) for i in range(m)];HH=5+4*d+2
        for _ in range(HH-sum(minD)):minD[rng.randrange(m)]+=1
        mult=[a-int(i<5)-int(i==k)-int(i==u) for i,a in enumerate(minD)]
        if min(mult)<0 or max(mult)>d:continue
        # Distribute the required powers over four-subsets, favouring high remaining degrees.
        for repeat in range(5):
            rem=mult.copy();g=[]
            for left in range(d,0,-1):
                forced=[i for i,x in enumerate(rem) if x==left]
                if len(forced)>4:break
                opts=[i for i,x in enumerate(rem) if x and x<left];rng.shuffle(opts)
                if len(opts)+len(forced)<4:break
                I=tuple(sorted(forced+opts[:4-len(forced)]));g.append(ordered[I])
                for i in I:rem[i]-=1
            if any(rem):continue
            g.sort()
            profiles=[tuple(s for s,e in enumerate([(0,1,2,3,4)]+[edges(m)[x] for x in g]) if i in e)
                for i in range(m) if i not in (j,k,l,u)]
            if any(len(x)%2 and n>1 for x,n in Counter(profiles).items()):continue
            key=tuple(g+[j,k,l,u])
            if key not in seen:G.append(key);seen.add(key)
            break
    return G
def save_graphs(g,tag):
    f=root/(tag+'-graphs.txt');f.write_text('\n'.join(' '.join(map(str,v)) for v in g)+'\n');return f
def main():
    m=int(sys.argv[1]);size=int(sys.argv[2]);batch=int(sys.argv[3]) if len(sys.argv)>3 else 0
    now=monotonic();target={7:2,9:463}[m];nseeds=4
    exe=binary();tag=f'B9-raw-{m}-{size}-{batch}';gs=make(m,size,87721+batch)
    gp=save_graphs(gs,tag);ss=[19173,19241,19319,19373][:nseeds];frames=[Frame(m,s) for s in ss]
    values=[]
    for s,f in zip(ss,frames):
        v=f.run(exe,gp,tag);values.append(v);print('raw',m,size,s,round(monotonic()-now,1),flush=True)
    vv=np.hstack(values);r,chosen=pivot(nm(vv.T));k=len(chosen)
    print('sampled raw rank',k,'upper',target,round(monotonic()-now,1),flush=True);assert k<=target
    graphs=[gs[i] for i in chosen];gp2=save_graphs(graphs,tag+'-selected')
    constraints=[f.constraints(v[chosen]) for f,v in zip(frames,values)]
    for s in [19411,19427,19447,19463]:
        f=Frame(m,s);v=f.run(exe,gp2,tag+'-selected');constraints.append(f.constraints(v))
    h=np.hstack([a for a,b in constraints]);sh=np.hstack([b for a,b in constraints])
    p=nm(h.T);_,ph=pivot(p);p=nm(np.hstack([h,sh]).T);_,ps=pivot(p)
    print('ranks hard, hard+shear',len(ph),len(ps),'remaining',k-len(ps),flush=True)
    out=W/(tag+'.json');out.write_text(json.dumps(dict(m=m,algorithm_seed=87721+batch,size=size,rank=k,expected=target,
        graphs=graphs,pivots=chosen,hard_rank=len(ph),full_rank=len(ps),seeds=ss+[19411,19427,19447,19463],
        inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),W/'B9RawJet.cs',W/'B9_positive_jet_space.py')}),separators=(',',':'))+'\n')
    print(sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
