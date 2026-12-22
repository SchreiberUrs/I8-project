"""Zero-Wick physical endpoint family: H,H,F_i,F_j on the short gravity line.
At the top isotropic locus the two four-forms have combined boost -4.
Both gravity arguments must have boost +2. Their traces, products as
endomorphisms and quadratic volume variations vanish. Only the two distinct
inverse-metric variations in the ordinary four-form kinetic term survive.
"""
from A0012_conditional_split import *
from A0012_endpoint_kernel import generator,action,c4metric
from itertools import combinations_with_replacement
from random import Random
sym5=tuple(combinations_with_replacement(range(5),2))
def Fc(h,c):
    u=exterior(vec(h),c);return csr(list(map(IX4.get,u)),[0]*len(u),list(u.values()),(330,1))
@cache
def hact(a,b):return action(4,a,b)+action(4,b,a)
@cache
def quartic(pair,row=0,ori=0,axis=0):
    hs,pol,ferm,S=raw_fields(1,row,ori,axis);i,j=pair
    assert i not in ferm and j not in ferm
    Fi,Fj=(Fc(hs[v],pol[v]) for v in pair)
    U=[u for u in (hact(a,b)@Fi for a,b in sym5)]
    V=[u for u in (hact(a,b)@Fj for a,b in sym5)]
    W=[]
    for ii,(a,b) in enumerate(sym5):
        L=generator(dual(a),dual(b))+generator(dual(b),dual(a))
        if not L.nnz:continue
        for jj,(c,d) in enumerate(sym5):
            val=int((U[ii].T@c4metric()@V[jj])[0,0])
            if val:
                R=c4metric()@hact(dual(c),dual(d))
                W.append((L,R,val*(1 if a==b else 2)*(1 if c==d else 2)))
    return W
@cache
def terminal(pair,u,v,row=0,ori=0,axis=0):
    dk=dC(unit(11,u));dz=dC(unit(11,v))
    E=csr_matrix((165,352),dtype=np.int64)
    for L,R,w in quartic(pair,row,ori,axis):E+=w*(dz.T@R.T@dk@L)
    E.eliminate_zeros();return E
def left_end(pair,k,r,cnf=(0,0,0)):
    B=csr_matrix((165,352),dtype=np.int64)
    for i in range(5):
        for j in range(5):
            if k[i] and r[j]:B+=k[i]*r[j]*terminal(pair,i,j,*cnf)
    B.eliminate_zeros();return B
def value(path,pair,q,cnf=(0,0,0)):
    hs,pol,ferm,S=raw_fields(1,*cnf)
    H=add(*(hs[i] for i in pair));r=add(q,scale(-1,H))
    end,spin,M=jet_chain(path,q,ZERO,True,jets(rawN(q)),hs,pol,ferm,S,0)
    assert not spin and r==end
    return tuple(zpair(M[0],zm(left_end(pair,k,r,cnf))) for k in (q,H))
def pivots(limit,cnf=(0,0,0)):
    rng=Random(31519);q=(1,3,-2,1,2)+(0,)*6
    hs,pol,ferm,S=raw_fields(1,*cnf)
    prs=[p for p in combinations((i for i in range(10) if i not in ferm),2) if quartic(p,*cnf)]
    @cache
    def step(m,i):
        v=add(q,*[hs[j] for j in range(10) if m>>j&1]);spin=not (sum(m>>j&1 for j in ferm)%2)
        u=add(v,hs[i])
        if i in ferm:
            H=dC(scale(-1,u) if spin else v).T@S[i]
            if not spin:H=H.T
            spin=not spin
        elif spin:H=S[i]
        else:H=CS(pol[i],v,hs[i])
        return mm(N(u) if spin else free()[0],mod(H))
    @cache
    def end(pair):
        H=add(*(hs[i] for i in pair));r=add(q,scale(-1,H))
        return tuple(mod(left_end(pair,k,r,cnf)) for k in (q,H))
    found=[]
    for count in range(limit):
        pair=rng.choice(prs);seq=[i for i in range(10) if i not in pair];rng.shuffle(seq)
        M=N(q);m=0
        for i in seq:
            M=mm(step(m,i),M);m|=1<<i
            if not M.nnz:break
        if not M.nnz:continue
        vals=[int(M.multiply(U).sum())%P for U in end(pair)]
        if any(vals):
            zo=value(seq,pair,q,cnf);assert [v%P for v in zo]==vals
            found.append(dict(pair=pair,order=seq,pivot=vals,integer=list(map(str,zo))))
            if len(found)>=3:break
    return dict(forms_allowing_quartic=len(prs),tried=count+1,q=q,cnf=cnf,pivots=found,
                nonzero_terminal_templates=sum(terminal(p,i,j,*cnf).nnz>0 for p in prs for i in range(5) for j in range(5)))
if __name__=='__main__':
    t=perf_counter();cnf=tuple(map(int,sys.argv[1:4])) if len(sys.argv)>1 else (0,0,0)
    z=pivots(1000,cnf);z['elapsed']=perf_counter()-t;print(json.dumps(z,indent=2))

