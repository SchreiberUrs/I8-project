"""Conserved transverse-traceless, gamma-traceless null Ward symbols.

Grade zero evaluates all stationary legs on the covariant null slice.
Grade one has one leg in its kernel. The two single-leg characters
are obtained from the divergence/trace and Clifford-trace gauge symbols.
All field statistics and all eleven conservation equations are imposed.
"""
from functools import cache
from pathlib import Path
from time import perf_counter
import json
from A0013_ward_independent import field_tables, grid, N, relabel, primes, controls, np
from A0012_physical_spin11 import primitive
from A0013_pole_dimensions import CASES, stats, D, CAP

ROOT = Path(__file__).resolve().parent
CASES9 = [x for x in CASES if sum(x) >= 4]


def one_prime(p,mode="live"):
    field, measure, determinant, ghosts = field_tables(p, physical=False)
    root = np.array([pow(primitive(N,p),j,p) for j in range(N)],dtype=np.int64)
    kernel = np.zeros_like(field)
    for offset in range(0,len(grid),1024):
        controls()
        q = slice(offset,offset+1024)
        x = grid[q].astype(np.int64).T
        dim = len(grid[q])
        ids = np.vstack((np.zeros((1,dim),dtype=np.int64),x,-x))
        h = np.zeros((D+4,dim),dtype=np.int64)
        h[0]=1
        for v in root[ids % N]:
            for d in range(1,D+4):
                h[d]=(h[d]+v*h[d-1])%p
        # D h = p.h - p tr(h)/2 and tr(h). On gauge images these
        # give p^2 xi and 2 p.xi, with one relation in degree two.
        kernel[0,:D+1,q] = h[:D+1]
        kernel[0,1:D+1,q] += h[:D]*ghosts[0,q]
        kernel[0,2:D+1,q] -= h[:D-1]
        # The gamma trace on the gauge image is slash(p) epsilon.
        kernel[2,:D+1,q] = h[:D+1]*ghosts[1,q]
        if mode=="classical":
            # The unrestricted form symbol adds the gauge image i_p Lambda^3.
            form_image=h[1:D+2]*determinant[2,q]-h[2:D+3]*ghosts[0,q]+h[3:D+4]
            field[1,:D+1,q]=(field[1,:D+1,q]+form_image)%p
            kernel[1,1:D+1,q]=h[:D]*determinant[2,q]
            kernel[1,2:D+1,q]-=h[:D-1]*ghosts[0,q]
            kernel[1,3:D+1,q]+=h[:D-2]
        elif mode=="bosonic":
            metric_image=h[1:D+2]*ghosts[0,q]
            metric_image[0]-=determinant[2,q]
            field[0,:D+1,q]=(field[0,:D+1,q]-metric_image)%p
            kernel[0,:D+1,q]=0
    kernel %= p
    field = (field-kernel)%p
    answer=np.zeros((2,len(CASES9)),dtype=np.int64)
    for offset in range(0,len(grid),1024):
        controls()
        q=slice(offset,offset+1024)
        b=len(grid[q])
        raw=[{} for _ in range(3)]
        for k in range(1,CAP+1):
            for a in range(3):
                val=field[a,:D//k+1][:,relabel[k][q]]
                raw[a][k]=val*((-1)**(k+1) if a==2 else 1)%p
        H,C,S=[stats(ch,p) for ch in raw]
        Sc=S.copy()
        for j in range(1,12):
            Sc[:,j:]+=(-1)**j*determinant[j,q]*S[:,:D+1-j]
        Sc%=p

        @cache
        def family(c,s):
            v=np.zeros((D+1,b),dtype=np.int64)
            for j in range(D+1):
                v[j:]+=C[c,j]*Sc[s,:D+1-j]
            return v%p

        @cache
        def marked(char,n):
            # Combine exactly one kernel leg with H^(n). The spin mark
            # is an ordinary labelled odd entry times the residual exterior power.
            v=np.zeros((D+1,b),dtype=np.int64)
            v[:]=0
            for j in range(D+1):
                v[j:]+=kernel[char,j,q]*H[n,:D+1-j]
            return v%p

        def avg(v):
            return int(((v%p)*measure[q]%p).sum())%p

        for i,(h,c,s) in enumerate(CASES9):
            d=D-s//2
            fam=family(c,s)
            answer[0,i]+=avg((H[h,:d+1]*fam[d::-1]).sum(axis=0))
            v=np.zeros(b,dtype=np.int64)
            if h: v+=(marked(0,h-1)[:d+1]*fam[d::-1]).sum(axis=0)
            if c and mode=="classical": v+=(marked(1,h)[:d+1]*family(c-1,s)[d::-1]).sum(axis=0)
            if s: v+=(marked(2,h)[:d+1]*family(c,s-1)[d::-1]).sum(axis=0)
            answer[1,i]+=avg(v)
        family.cache_clear()
        marked.cache_clear()
    return answer%p*pow(N**5,-1,p)%p


def main():
    start=perf_counter()
    old=json.loads((ROOT/'A0013-form-ward-counts.json').read_bytes())
    partial={(h,c,s):v for n,h,c,s,g,v in old['rows'] if g=='action'}
    full={tuple(z[:3]):z[-1] for z in json.loads((ROOT/'A0013-ward-blocks.json').read_bytes())['rows']}
    anchors={tuple(map(int,k.split(','))) for k in json.loads((ROOT/'A0013-target-species.json').read_bytes())['ninth_anchors']}
    bound=max(partial[x] for x in CASES9)
    a=np.zeros((2,len(CASES9)),dtype=object)
    mod=1
    receipts=[]
    for p in primes(N):
        st=perf_counter()
        z=one_prime(p)
        for (h,c,s),v,w in zip(CASES9,*z):
            if not h+s: assert v==full[h,c,s]%p and w==0
            if h+s==1: assert (v+w)%p==partial[h,c,s]%p
        if mod>bound:
            assert (a%p).tolist()==z.tolist()
            check=p
            break
        a+=mod*((z.astype(object)-a)*pow(mod,-1,p)%p)
        mod*=p
        receipts.append([p,perf_counter()-st])
    totals={k:[0,0,0] for k in range(4,10)}
    anchor_one=0
    for x,u,e in zip(CASES9,*a):
        assert full[x]<=u<=u+e<=partial[x]
        n=sum(x)
        for i,v in enumerate((u,e,partial[x])): totals[n][i]+=int(v)
        if x in anchors: anchor_one+=int(e)
    before=749+sum(z[2] for z in totals.values())
    support=before-totals[9][2]+totals[9][0]+anchor_one
    print(json.dumps(dict(rows=[[*x,int(u),int(e)] for x,u,e in zip(CASES9,*a)],
        columns=['h','c','psi','all null transverse-traceless/gamma-traceless','one defect'],
        totals=totals,anchor_one=anchor_one,previous=before,compressed_rows=support,
        mathematical_bound=bound,modulus=str(mod),independent_prime=check,
        primes_and_seconds=receipts,seconds=perf_counter()-start),indent=2))

if __name__=='__main__':
    main()
