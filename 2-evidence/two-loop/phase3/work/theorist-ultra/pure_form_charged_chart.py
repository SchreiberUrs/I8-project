"""A common fixed-plane two-recoil chart with pure-form charged bosons, plus zero-normalization sixth-charge variations."""
from metric_free_charged_lift import *
from clebsch_nine_form_rank import matrix_row,evaluate,WITNESS
from clebsch_mixed_boundary import CHOICE,topH,ev,pad,ip,ivec
from clebsch_nine_form_boundary import mc,modq,prepare,shuffles
from itertools import product
from time import monotonic
from hashlib import sha256
def ann(H,v,rho):
    R,pv=small_rref([list(map(Q,x)) for x in (H,v)],4)
    for j in range(4):
        if j in pv:continue
        w=[Q(0)]*4;w[j]=1
        for k,a in enumerate(pv):w[a]=-R[k][j]
        if any(blade2(w,rho)):return tuple(w)
    raise ArithmeticError
def lift_cov(ks,s):
    a=list(s)+[-sum(x*y for x,y in zip(s,ks))/Q(ks[4])]
    return {1<<(5+i):v for i,v in enumerate(a) if v}
def formseed(o,v,theta,rho):
    k=hc.geom()[9-o];v3={1<<i:x for i,x in enumerate(v) if x}
    c=ct.exterior(v3,ct.exterior(lift_cov(k,theta),lift_cov(k,rho)))
    c=sums((-Q(1,8),c));H,C=free(o,v,theta,rho)
    assert not H and wedge(k,C)==wedge(k,c)
    return wedge(k,c)
def packets(d,p):
    rr,theta,V,U,low=chart(d);H=(4,2,2,3);spec=[]
    for j,(v,u) in enumerate(zip(V,U)):
        rho=rr[j//2];th=theta[j//2];z=ann(H,v,rho)
        for o in range(2):
            b=8+o;ks=hc.geom()[9-o];kb=hc.geom()[b]
            cb=sums(*((t,hc.exceptional(o,ax)[b][1]) for ax,t in enumerate(u) if t))
            fb=mc(wedge(kb,cb),p);ys=[mc(formseed(o,v,t,rho),p) for t in (th,z)]
            weight=modq(Q(-2) if o==0 else Q(-1,128),p);spec.append((j,o,rho,kb,ks,fb,ys,weight,z))
    return spec
def nine(d,i,p,spec):
    base=None;free=[]
    for j,o,rho,kb,ks,fb,ys,wt,z in spec:
        pair=[]
        for fy in ys:
            prepared=prepare(d,i,p,headlist=[(kb,ks,fb,fy,wt)],mass=rho)
            pair.append(matrix_row(d,i,p,prepared))
        base=pair[0] if base is None else (base+pair[0])%p
        free.append(pair[1])
    return base,np.array(free)
def mixed(d,i,p,spec):
    waves=list(fields(d,i));hs=[pad(tuple(modq(x,p) for x in k)) for k,c in waves];c=[mc(z,p) for k,z in waves]
    h=np.array([k[:4] for k in hs],np.int64);F=[mc(wedge(k,z),p) for k,z in zip(hs,c)];J=[G['formcontract'](z,9) for z in c]
    wa=np.array([[[ivec(u,j).get(1<<(5+a),0)%p for a in range(4)] for u in hs] for j in J],np.int64);e=wa@h.T%p
    g,_=d['support'][i];m,n=map(tuple,d['margins'][g]);mi,*v=shuffles(m,n)
    la=np.array([e[v[3],v[a],v[4]]*e[v[4],v[b],v[3]]%p for a,b in product(CHOICE[0],repeat=2)])
    rb=np.array([e[v[5],v[a],v[6]]*e[v[6],v[b],v[5]]%p for a,b in product(CHOICE[1],repeat=2)]).T
    live=np.any(la,axis=0)&np.any(rb,axis=1);L=la[:,live];R=rb[live,:].astype(np.float64);mi=mi[live];A,B,C,D,E,U,V=[x[live] for x in v]
    base=np.zeros(256,np.int64);free=[]
    for j,o,rho,kb,ks,fb,ys,weight,z in spec:
        den=np.array([pow(int(x),-1,p) for x in (h@np.array(rho))%p],np.int64)
        score=weight*modq(Q(4,2*kb[4]),p)%p
        Hpos=np.array([[[int(T.get((a,b),0))%p for b in range(4)] for a in range(4)] for z0 in F for T in [topH(z0,fb,2)]],np.int64)
        gp=np.einsum('ia,iab,ib->i',wa[A,U],Hpos[mi],wa[B,V])%p
        fq=np.array([[ip(ivec(ev(5+a),fb),cc)%p for cc in c] for a in range(4)],np.int64)
        t=wa@fq%p;IC=(e[B,V,C]*t[A,U,C]+e[A,U,C]*t[B,V,C])%p
        vals=[]
        for fy in ys:
            hn=np.array([[[int(T.get((a+5,b+5),0))%p for b in range(4)] for a in range(4)] for z0 in F for T in [topH(z0,fy,-2)]],np.int64)
            gn=h@hn@h.T%p
            inner=np.array([[[ip(ivec(ev(a),fy),ivec(ev(b),z0))%p for b in range(4)] for a in range(4)] for z0 in F],np.int64)
            ix=(h@(inner+inner.transpose(0,2,1))@h.T)%p
            t=score*((gp*ix[C,A,B]-gn[mi,A,B]*IC)%p)%p*den[mi]%p
            assert len(t)*(p-1)**2<2**53
            vals.append((((L*t%p).astype(np.float64)@R).astype(np.int64)%p).ravel())
        base=(base+vals[0])%p;free.append(vals[1])
    return base,np.array(free)
def run(cap=214,p=1013,save=False):
    f=hc.HERE/'clebsch-regular-detector.json';assert sha256(f.read_bytes()).hexdigest()=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e'
    d=json.loads(f.read_bytes());S=packets(d,p);B=[];A=[];st=monotonic()
    for i in range(cap):
        b,a=nine(d,i,p,S[::2]);c,v=mixed(d,i,p,S[::2])
        if i in (0,37,173):
            b1,a1=nine(d,i,p,S[1::2]);c1,v1=mixed(d,i,p,S[1::2]);assert all(np.array_equal(x,y) for x,y in ((b,b1),(a,a1),(c,c1),(v,v1)))
        B.append(2*np.r_[b,c]%p);A.extend(2*np.column_stack((a,v))%p)
        if (i+1)%24==0:print('pure-form chart ensembles',i+1,'seconds',round(monotonic()-st,1),flush=True)
    bb=np.array(B,np.uint16);aa=np.array(A,np.uint16)
    from angular_boundary_rank import eliminate
    rows,cols,rem=eliminate(aa,bb.astype(np.int64),p)
    from hard_covector import rank
    print('zero-volume read rank, further baseline rank',len(rows),rank(rem,p),'elapsed',round(monotonic()-st,1),flush=True)
    if save:np.savez_compressed(hc.HERE/('clebsch-pure-form-'+str(p)+'.npz'),baseline=bb,zero=aa,rows=rows,cols=cols)
    return bb,aa
if __name__=='__main__':
    import sys
    run(*map(int,[a for a in sys.argv[1:] if not a.startswith('--')]),save='--save' in sys.argv)
