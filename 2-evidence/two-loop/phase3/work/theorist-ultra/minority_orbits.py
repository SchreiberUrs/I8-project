"""SL2 orbit of a chosen eight-slot color multiplicity on the four-plane harmonic rule."""
from two_color_harmonic import *
from math import comb,prod
from functools import cache
@cache
def transform(k):
    ts=list(product(*(range(m+1) for m in PAT)));q=[];keys=[]
    for i,c in enumerate(ts):
        if sum(c)!=k:continue
        for j in range(9):
            w=[0]*len(ts)
            for ix,d in enumerate(ts):
                if sum(d)!=j:continue
                if j>=k and all(a<=b for a,b in zip(c,d)):w[ix]=prod(comb(b,a) for a,b in zip(c,d))
                if j<k and all(a>=b for a,b in zip(c,d)):w[ix]=prod(comb(m-b,m-a) for m,a,b in zip(PAT,c,d))
            if any(w):q.append(w);keys.append((c,j))
    return np.asarray(q,np.int64),keys
def run(save):
    st=monotonic();ref=hc.HERE/'two-color-harmonic-integers.npz';a=np.load(ref)['table'].astype(str)
    a=np.array([int(x) for x in a.flat],dtype=object).reshape(a.shape);P=1009;red=np.asarray(a%P,np.int64);pr=Projection(P);win=None
    for k in range(1,5):
        V,keys=transform(k);r=[]
        for i,x in enumerate(red):
            z=V@x%P;b,u=pr.project(z[:,:-1]);r.append(np.column_stack((b,u,z[:,-1])))
        m=np.vstack(r);cols=pivots(m,P)[0]
        print('all rational basis changes in each plane; minority',k,'polarization submodule rank',len(pivots(V,P)[0]),'per plane; projected',len(cols),'source adds',430 in cols,'seconds',round(monotonic()-st,1),flush=True)
        if 430 in cols and win is None:win=(k,V,keys,m)
    if not save or win is None:return
    k,V,keys,m=win;cols=pivots(m,P)[0];ix=pivots(m[:,cols].T,P)[0]
    # These exact coefficient rows are linear combinations of actual k-minority products at ordinary bases.
    A=np.vstack([V[i%len(V)].astype(object)@a[i//len(V)] for i in ix]);T=system(A[:,:-1],A[:,-1]);r=np.asarray(T%P,np.int64);cols=pivots(r,P)[0]
    priority=np.r_[np.arange(len(ix),len(T)),np.arange(len(ix))];rows=priority[pivots(r[priority][:,cols].T,P)[0]].tolist();Z,R=flint_types()
    v=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in cols])),algorithm='dixon');nn,de=v.numer_denom();w=[int(nn[i,0]) for i in range(len(rows))];de=int(de)
    assert all(sum(v*T[i,j] for i,v in zip(rows,w))==80*de*int(j==375) for j in range(376))
    z=dict(minority=k,support=[[ix[i]//len(V),*keys[ix[i]%len(V)]] for i,v in zip(rows,w) if i<len(ix) and v],numerators=[str(v) for i,v in zip(rows,w) if i<len(ix) and v],auxiliary_rows=[i-len(ix) for i,v in zip(rows,w) if i>=len(ix) and v],auxiliary_numerators=[str(v) for i,v in zip(rows,w) if i>=len(ix) and v],denominator=str(de),source_table_sha256=sha256(ref.read_bytes()).hexdigest(),checked=376)
    (hc.HERE/'minority-orbit-exact.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact orbit calibration, minority',k,'basis-coefficient rows',len(z['support']),'digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run('--save' in sys.argv)

