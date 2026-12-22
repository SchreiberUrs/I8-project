"""Construct and certify an ordinary functional annihilating both nine-field boundary species over Q."""
from clebsch_joint_boundary import compute
from clebsch_curvature_boundary import *
from clebsch_nodal_correction import nodal,normalized_alpha
from clebsch_exact_detector import flint_types
from math import lcm,gcd
from collections import defaultdict
def clear_any(mats,denoms):
    dd=lcm(*map(abs,denoms));out=sum((v*(dd//int(z)) for v,z in zip(mats,denoms)),np.zeros(len(mats[0]),dtype=object))
    div=reduce(gcd,map(int,out),dd);return out//div,dd//div
def combined(x,y):
    a,b=x;q,r=y;g=lcm(b,r)
    return np.concatenate((a*(g//b),q*(g//r))),g

def curvature_mode(m,coef,ctab,word,e):
    geom,L,R,v=word[m]
    if not len(geom):return np.zeros(3375,dtype=object)
    t=sum((a*z[m] for a,z in zip(coef,ctab) if a),np.zeros(ctab.shape[2:],dtype=object))
    f=(e[v[2],m,v[5]]*t[v[4],v[3],v[6]]+e[v[3],m,v[6]]*t[v[4],v[2],v[5]])*geom
    return exact_mm(L,R,f).ravel()
def maker(den,k,hs,func,active,nwork):
    if nwork>=2:
        B=[[func(m,tuple(int(l==j) for l in range(3))) for j in range(3)] for m in range(9)]
        def entry(m,c):return sum((int(x)*y for x,y in zip(c,B[m])),np.zeros(len(B[m][0]),dtype=object))
    else:entry=func
    def calc(c):
        dens=list(k*(hs@np.array(c,dtype=object)))
        return clear_any([entry(m,c) for m in range(9)],dens)
    return calc
def run(cap=214,save=False):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());s0=compute(1009);assert not np.any(s0['rem'])
    loc=s0['rows'];cc=[(s0['forms']+ [2400+j for j in s0['curves']])[x] for x in s0['cols']]
    c0,c1,c2,nodes=s0['conic'];alpha=normalized_alpha(d);by=defaultdict(list)
    for j,(i,t) in enumerate(loc):by[i].append((j,t))
    Z,QQ=flint_types();basis=[None]*len(loc);dens=[None]*len(loc);y=Z(1,5775);yd=1;st=monotonic()
    for i in range(cap):
        h,e,adj,den,k=exact_modes(d,i);order=ordered(d,i,e);hs=np.array([[sum(x*b for x,b in zip(a,v)) for a in BAS] for v in h],dtype=object)
        calc=maker(den,k,hs,lambda m,c:one_mode(m,c,adj,order),by[i],len(by[i]))
        ee,d2,ds,cp,hh,cd,ck=geom_curv(d,i);ww=curvature_words(d,i,ee,d2,ds);hc0=np.asarray(hh,dtype=object)@np.array(BAS,dtype=object).T
        calc2=maker(cd,ck,hc0,lambda m,c:curvature_mode(m,c,cp,ww,ee),by[i],len(by[i]))
        a,b=combined(calc(c0),calc2(c0))
        yd1=b*alpha[i].denominator;dd=lcm(yd,yd1);row=Z([list(map(int,a))])
        y=y*(dd//yd)+row*(int(alpha[i].numerator)*(dd//yd1));yd=dd
        for j,t in by[i]:
            c=tuple(map(int,nodal(c0,c1,c2,t)))
            aa,bb=combined(calc(c),calc2(c));x,z=clear_any([aa,-a],[bb,b])
            assert np.array_equal(np.array(x[cc]%1009,np.int64)*pow(int(z),-1,1009)%1009,s0['rect'][j]),(i,t)
            basis[j]=Z([list(map(int,x))]);dens[j]=z
        if (i+1)%24==0:print('joint exact ensembles',i+1,'ordinary differences',sum(x is not None for x in basis),'elapsed',round(monotonic()-st,1),flush=True)
    if cap<214:return
    y0=[int(y[0,j]) for j in range(5775)];div=reduce(gcd,y0,yd);y0=[v//div for v in y0];yd//=div
    # Solve using the pivot columns and certify the other 4,825 columns by a single integer sum.
    print('starting exact solve',len(cc),'by',len(cc),'target denominator digits',len(str(yd)),'seconds',round(monotonic()-st,1),flush=True)
    sub=Z([[int(w[0,j]) for j in cc] for w in basis])
    rr=QQ(sub.transpose()).solve(QQ(Z([[y0[j]] for j in cc])),algorithm='dixon');ns,div=rr.numer_denom()
    got=Z(1,5775)
    for i,w in enumerate(basis):got+=w*ns[i,0]
    assert all(int(got[0,j])==int(div)*v for j,v in enumerate(y0))
    weights=defaultdict(Q,{(i,0):v for i,v in enumerate(alpha)})
    for j,key in enumerate(loc):
        w=Q(-int(ns[j,0])*dens[j],int(div)*yd);weights[key]+=w;weights[key[0],0]-=w
    assert all(sum(v for (j,t),v in weights.items() if j==i)==alpha[i] for i in range(214))
    total=lcm(*(v.denominator for v in weights.values()));keys=sorted(k for k,v in weights.items() if v)
    res=dict(fourier_file='clebsch-regular-detector.json',fourier_sha256=sha256((hc.HERE/'clebsch-regular-detector.json').read_bytes()).hexdigest(),basis=BAS,conic=[list(c) for c in (c0,c1,c2)],nodes=nodes,pairs=[list(k) for k in keys],numerators=[str(int(weights[k]*total)) for k in keys],denominator=str(total),verified_nine_form_identities=2400,verified_curvature_identities=3375,verified_ensemble_weight_sums=214,pivot_columns=cc,convention='rho(t)=(c0+t*c1+t^2*c2) BAS. The listed weights apply directly to the indexed ensemble at that t. Fixed a=e0/21.')
    print('all 5,775 rational identities verified; ordinary evaluations',len(keys),'shifted',sum(t!=0 for i,t in keys),'denominator digits',len(str(total)),'elapsed',round(monotonic()-st,1),flush=True)
    if save:(hc.HERE/'clebsch-joint-nodal-exact.json').write_text(json.dumps(res,indent=2)+'\n')
    return res
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 214,'--save' in sys.argv)

