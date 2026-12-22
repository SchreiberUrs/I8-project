"""Move the sixth hard positive supercharge through all ten bivectors, retaining its strict volume and its charged physical return."""
from charged_killing_homotopy import *
from functools import lru_cache
import numpy as np
@lru_cache(None)
def lower_spin(o,ax,pair):
    k=hc.geom()[9-o];a=tuple(int(i==ax) for i in range(5));C=hc.form(k,a)
    A={sum(1<<i for i in pair):Q(1)}
    return screen_spin(k,G['q_even'](vec(k),A,{},C))
def return_table(rho,o,fieldstrength=False):
    kb=hc.geom()[8+o];ks=hc.geom()[9-o];p=vec(ks);A=tuple(combinations(range(5),2))
    B={1<<(5+i)|1<<9:Q(x,2) for i,x in enumerate(rho) if x}
    ep=sums((-1,G['slash'](B,{0:Q(1)})));out=[];norm=[]
    for pair in A:
        v=defaultdict(Q)
        for ax in range(4):
            raw=lower_spin(o,ax,pair);H,C=physical(ks,*G['q_odd'](p,ep,raw))
            assert not any(physical(ks,*G['q_odd'](p,{0:Q(1)},raw)))
            b=hc.exceptional(o,ax)[8+o][1]
            if fieldstrength:b=wedge(kb,b);C=wedge(ks,C)
            for typ,z in enumerate((H,C)):
                for a,x in b.items():
                    for m,y in z.items():v[typ,a,m]+=x*y
        out.append(clean(v));i,j=pair;norm.append(kb[i]*ks[j]-kb[j]*ks[i])
    return out,norm
def rank_data(tabs,norm):
    from clebsch_upper_projection import pivots
    p=1009;keys=sorted(set().union(*tabs))
    D=np.array([[int(Q(v.get(k,0)).numerator)*pow(Q(v.get(k,0)).denominator,-1,p)%p for k in keys] for v in tabs],np.int64)
    c=pivots(D,p)[0];r=len(c);aug=np.column_stack((D,np.array(norm,np.int64)))
    rr=len(pivots(aug,p)[0])
    # Exact annihilator and its pairing with the six-charge lift volume (small matrices).
    M=[[Q(tabs[i].get(keys[j],0)) for i in range(len(tabs))] for j in c]
    R,pv=small_rref(M,len(tabs))
    null=[]
    for f in range(len(tabs)):
        if f in pv:continue
        w=[Q(0)]*len(tabs);w[f]=Q(1)
        for l,k in enumerate(pv):w[k]=-R[l][f]
        assert not sums(*((x,t) for x,t in zip(w,tabs) if x))
        null.append((w,sum(a*b for a,b in zip(w,norm))))
    return r,rr,null
def small_rref(M,n):
    M=[row.copy() for row in M];piv=[];r=0
    for j in range(n):
        i=next((i for i in range(r,len(M)) if M[i][j]),None)
        if i is None:continue
        M[r],M[i]=M[i],M[r];v=M[r][j];M[r]=[x/v for x in M[r]]
        for i,row in enumerate(M):
            if i!=r and row[j]:M[i]=[a-row[j]*b for a,b in zip(row,M[r])]
        piv.append(j);r+=1
        if r==len(M):break
    return M,piv
def main():
    rho=(21,-84,-15,38)
    for o in range(2):
        A,vol=return_table(rho,o)
        for tag,T in [('H',[{k:v for k,v in t.items() if k[0]==0} for t in A]),('C',[{k:v for k,v in t.items() if k[0]==1} for t in A]),('both',A)]:
            r,z,n=rank_data(T,vol);print('orientation',o,tag,'rank with/without volume',z,r,'kernel volumes',[str(v) for w,v in n],flush=True)
if __name__=='__main__':main()
