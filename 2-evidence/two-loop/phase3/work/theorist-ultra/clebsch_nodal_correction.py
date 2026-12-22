"""A sparse exact ordinary angular-node correction preserving every ensemble's strict upper weight."""
from clebsch_exact_nine_angular import *
from clebsch_angular_nodes import build,shifts,nodal

def select(d,p,ref,arc):
    conic=build(p);angles=[];offset=0;loc=[];rks=[]
    for i in range(len(d['support'])):
        S=shifts(d,i,p,conic);u=S.shape[1]
        angles.append(S@arc[offset:offset+u].astype(np.int64)%p)
        loc.extend((i,t) for t in conic[-1][1:]);offset+=u
        rks.append(rank(S,p))
    assert offset==len(arc)
    rows=np.vstack(angles);ir,ic,rem=eliminate(rows,ref.astype(np.int64),p)
    assert len(ir)==214 and not np.any(rem)
    return conic,[loc[j] for j in ir],ic,rows[ir],rks
def normalized_alpha(d):return [Q(int(v),int(d['denominator'])) for v in d['numerators']]
def exact(d,cap,save):
    p=1009;X=np.load(hc.HERE/'clebsch-nine-angular-1009.npz');B=X['baseline'];A=X['angular']
    conic,picks,cols,P,rks=select(d,p,B,A);c0,c1,c2,nodes=conic
    by=defaultdict(list)
    for j,(i,t) in enumerate(picks):by[i].append((j,t))
    print('selected',len(picks),'ordinary shifts on',len(by),'ensembles; mod-p angular-node ranks',Counter(rks),flush=True)
    bs=[];ex=[None]*214;st=monotonic()
    for i in range(cap):
        h,e,adj,den,k=exact_modes(d,i);order=ordered(d,i,e)
        hs=np.array([[sum(x*y for x,y in zip(b,v)) for b in BAS] for v in h],dtype=object)
        if len(by[i])>=2:
            comp=[[one_mode(m,tuple(int(j==l) for j in range(3)),adj,order) for l in range(3)] for m in range(9)]
            def calc(co):
                return cleared([sum((int(c)*v for c,v in zip(co,z)),np.zeros(2400,dtype=object)) for z in comp],list(k*(hs@np.array(co,dtype=object))))
        else:
            def calc(co):
                return cleared([one_mode(m,co,adj,order) for m in range(9)],list(k*(hs@np.array(co,dtype=object))))
        a,b=base=calc(c0);bs.append(base)
        assert np.array_equal(redrow(base,p),B[i]),i
        for j,t in by[i]:
            aa,bb=calc(tuple(map(int,nodal(c0,c1,c2,t))))
            ex[j]=cleared([aa,-a],[bb,b])
            assert np.array_equal(redrow(ex[j],p),P[j]),('shift',i,t)
        if (i+1)%32==0:print('exact direct ensembles',i+1,'seconds',round(monotonic()-st,1),flush=True)
    if cap<214:return
    from clebsch_exact_detector import flint_types
    Z,R=flint_types();alpha=normalized_alpha(d)
    y,dd=cleared([v.numerator*x for v,(x,bb) in zip(alpha,bs)],[v.denominator*bb for v,(x,bb) in zip(alpha,bs)])
    M=Z([list(map(int,z[0])) for z in ex]);sub=Z([[int(x[j]) for j in cols] for x,b in ex])
    rr=R(sub.transpose()).solve(R(Z([[int(y[j])] for j in cols])),algorithm='dixon');num,div=rr.numer_denom()
    got=num.transpose()*M
    assert all(int(got[0,j])==int(div)*int(y[j]) for j in range(2400))
    co=[Q(-int(num[j,0])*b,int(div)*dd) for j,(x,b) in enumerate(ex)]
    weights=defaultdict(Q,{(i,0):v for i,v in enumerate(alpha)})
    for key,w in zip(picks,co):weights[key]+=w;weights[key[0],0]-=w
    assert all(sum(v for (j,t),v in weights.items() if j==i)==alpha[i] for i in range(214))
    total=lcm(*(v.denominator for v in weights.values()));keys=sorted(k for k,v in weights.items() if v)
    res=dict(fourier_file='clebsch-regular-detector.json',fourier_sha256=sha256((hc.HERE/'clebsch-regular-detector.json').read_bytes()).hexdigest(),basis=BAS,conic=[list(x) for x in (c0,c1,c2)],nodes=nodes,pairs=[list(k) for k in keys],numerators=[str(int(weights[k]*total)) for k in keys],denominator=str(total),verified_nine_form_identities=2400,verified_ensemble_weight_sums=214,selected_shift_minor_columns=cols,convention='rho(t)=(c0+t*c1+t^2*c2) BAS; fixed a=e0/21; apply the listed weights directly to the indexed ensemble at its indicated t')
    print('exact evaluations',len(keys),'shifted',sum(t!=0 for i,t in keys),'common denominator digits',len(str(total)),'verified columns',len(y),'elapsed',round(monotonic()-st,1),flush=True)
    if save:(hc.HERE/'clebsch-nine-nodal-exact.json').write_text(json.dumps(res,indent=2)+'\n')
    return res
if __name__=='__main__':
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes())
    exact(d,int(sys.argv[1]) if len(sys.argv)>1 else 214,'--save' in sys.argv)

