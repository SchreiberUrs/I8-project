"""Actual ordinary five-to-three polarization products at the common harmonic tuple."""
from minority_orbits import *
def run(save):
    st=monotonic();P=1009;ref=hc.HERE/'two-color-harmonic-integers.npz';z=np.load(ref)['table'].astype(str);A=np.array([int(x) for x in z.flat],dtype=object).reshape(z.shape);red=np.asarray(A%P,np.int64)
    V,keys=transform(3);pats=list(dict.fromkeys(c for c,j in keys));pr=Projection(P);blocks=[];actions=[];labels=[]
    for mode,t in [('upper',0)]+[(a,i) for i in (1,-1,2,-2,3) for a in ('upper','lower')]:
        VV=[]
        for pat in pats:
            w=sum((v*t**abs(j-3) for v,(c,j) in zip(V,keys) if c==pat and (j>=3 if mode=='upper' else j<=3)),np.zeros(V.shape[1],np.int64))
            VV.append(w)
        VV=np.stack(VV)
        for plane in range(4):
            x=VV@red[plane]%P;b,u=pr.project(x[:,:-1]);blocks.append(np.column_stack((b,u,x[:,-1])));actions.append(VV);labels.append((plane,mode,t))
    # Prioritize a compact list of experimentally distinct ordered color pairs.
    used=[];keep=[];remaining=list(range(len(blocks)))
    while remaining:
        best=None
        if used:old,Q=pivots(np.vstack([blocks[j] for j in used]),P);Q=Q[:len(old)]
        for i in remaining:
            v=blocks[i];res=(v-v[:,old]@Q)%P if used else v
            c=pivots(res,P)[0];score=(430 in c,len(c),-i)
            if best is None or score>best[0]:best=score,i
        sc,i=best;used.append(i);remaining.remove(i)
        if sc[0]:break
    m=np.vstack([blocks[i] for i in used]);cols=pivots(m,P)[0];assert 430 in cols;idx=pivots(m[:,cols].T,P)[0]
    ls=[(used[r//len(pats)],r%len(pats)) for r in idx];a=np.stack([actions[i][k].astype(object)@A[labels[i][0]] for i,k in ls]);T=system(a[:,:-1],a[:,-1]);r=np.asarray(T%P,np.int64);c=pivots(r,P)[0];n=len(a);prior=np.r_[np.arange(n,len(T)),np.arange(n)];rows=prior[pivots(r[prior][:,c].T,P)[0]].tolist();Z,R=flint_types()
    v=R(Z(T[rows][:,c].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in c])),algorithm='dixon');num,de=v.numer_denom();ws=[int(num[i,0]) for i in range(len(rows))];de=int(de)
    assert all(sum(w*T[r,j] for r,w in zip(rows,ws))==80*de*int(j==375) for j in range(376))
    support=[[list(labels[ls[r][0]]),pats[ls[r][1]]] for r,w in zip(rows,ws) if r<n and w]
    z=dict(planes=[[u.tolist(),v.tolist()] for u,v in bases(4)],H=H.tolist(),pattern=PAT,support=support,numerators=[str(w) for r,w in zip(rows,ws) if r<n and w],auxiliary_rows=[r-n for r,w in zip(rows,ws) if r>=n and w],auxiliary_numerators=[str(w) for r,w in zip(rows,ws) if r>=n and w],denominator=str(de),minority=3,rule='For upper use (u+t*v,v); for lower use (u,v+t*u). Assign the second vector k_s times at each frequency and the first m_s-k_s times. Multiply the listed weight by 1/product_s (k_s! (m_s-k_s)!) for the fully labelled ordinary product.',table_sha256=sha256(ref.read_bytes()).hexdigest(),checked=376)
    if save:(hc.HERE/'five-three-ordinary-exact.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('ordinary 5:3',len(support),'ordered color pairs',len(set(tuple(v[0]) for v in support)),'planes',len(set(v[0][0] for v in support)),'denominator digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run('--save' in sys.argv)
