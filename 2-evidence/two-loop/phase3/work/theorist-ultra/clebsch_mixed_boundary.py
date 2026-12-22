"""A mixed RF^8 family with 256 independent derivative assignments, coefficient extraction on the Clebsch Fourier words."""
from mixed_nine_symbol import *
CHOICE=((0,1,5,6),(0,1,3,4))
def prep(d,i,p):
    waves=list(fields(d,i));hs=[pad(tuple(modq(x,p) for x in k)) for k,c in waves];c=[mc(z,p) for k,z in waves]
    h=np.array([k[:4] for k in hs],np.int64);F=[mc(ewed(k,z),p) for k,z in zip(hs,c)];J=[G['formcontract'](z,9) for z in c]
    wa=np.array([[[ivec(u,j).get(1<<(5+a),0)%p for a in range(4)] for u in hs] for j in J],np.int64)
    e=(wa@h.T)%p
    g,_=d['support'][i];m,n=map(tuple,d['margins'][g]);mi,*v=shuffles(m,n)
    la=np.array([e[v[3],v[a],v[4]]*e[v[4],v[b],v[3]]%p for a,b in product(CHOICE[0],repeat=2)])
    rb=np.array([e[v[5],v[a],v[6]]*e[v[6],v[b],v[5]]%p for a,b in product(CHOICE[1],repeat=2)]).T
    live=np.any(la,axis=0)&np.any(rb,axis=1);L=la[:,live];R=rb[live,:];mi=mi[live];v=[a[live] for a in v]
    A,B,C,D,E,U,V=v;corex=np.zeros((3,len(mi)),np.int64);rho=d['charged_recoil']['covector'];den=(h@np.asarray(rho))%p
    den=np.array([pow(int(x),-1,p) for x in den],np.int64)
    for o,ax in product(range(2),range(4)):
        bi=8+o;si=9-o;kb=hc.geom()[bi];ks=hc.geom()[si];score=modq((Q(-2) if o==0 else Q(-1,128))*Q(4,2*kb[4]),p)
        fb=mc(ewed(kb,hc.exceptional(o,ax)[bi][1]),p)
        Hpos=np.array([[[int(T.get((a,b),0))%p for b in range(4)] for a in range(4)] for z in F for T in [topH(z,fb,2)]],np.int64)
        gp=np.einsum('ia,iab,ib->i',wa[A,U],Hpos[mi],wa[B,V])%p
        fq=np.array([[ip(ivec(ev(5+a),fb),cc)%p for cc in c] for a in range(4)],np.int64)
        t=wa@fq%p;IC=(e[B,V,C]*t[A,U,C]+e[A,U,C]*t[B,V,C])%p
        for l,charge in enumerate(BAS):
            _,_,cy=partner_seed(o,ax,charge);fy=mc(ewed(ks,{m:x for m,x in cy.items() if wgt(m)==-1}),p)
            hn=np.array([[[int(T.get((a+5,b+5),0))%p for b in range(4)] for a in range(4)] for z in F for T in [topH(z,fy,-2)]],np.int64)
            gn=(h@hn@h.T)%p
            inner=np.array([[[ip(ivec(ev(a),fy),ivec(ev(b),z))%p for b in range(4)] for a in range(4)] for z in F],np.int64)
            ix=(h@(inner+inner.transpose(0,2,1))@h.T)%p
            corex[l]+=score*((gp*ix[C,A,B]-gn[mi,A,B]*IC)%p)
    coeff=np.zeros((9,3,256),np.int64)
    for m in range(9):
        hit=mi==m;rr=R[hit].astype(np.float64);ll=L[:,hit]
        assert len(rr)*(p-1)**2<2**53
        for l in range(3):
            z=corex[l,hit]%p*den[m]%p
            coeff[m,l]=(((ll*z%p).astype(np.float64)@rr).astype(np.int64)%p).ravel()
    return coeff
def scan(p=1009,cap=214,save=False):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());st=monotonic();bs=[];ang=[]
    for i in range(cap):
        C=prep(d,i,p);h,r=params(d,i,p);gs={}
        for j,z in enumerate(h):gs.setdefault(tuple(z),[]).append(j)
        bs.append(np.array([21,15,-19])@C.sum(axis=0)%p)
        for ids in gs.values():
            hh=r[ids[0]];a=next(j for j,v in enumerate(hh) if v);T=C[ids].sum(axis=0)%p
            for j in range(3):
                if j!=a:ang.append((hh[a]*T[j]-hh[j]*T[a])%p)
        if (i+1)%32==0:print('mixed geometries',i+1,'elapsed',round(monotonic()-st,1),flush=True)
    B=np.array(bs,np.int64);A=np.array(ang,np.int64);rn=rank(np.vstack((A,B)),p)
    print('RF^8 fixed/total ranks',rank(B,p),rn,'fixed nonzero entries',np.count_nonzero(B),flush=True)
    if save:np.savez_compressed(hc.HERE/('clebsch-mixed-angular-'+str(p)+'.npz'),angular=A.astype(np.uint16),baseline=B.astype(np.uint16))
    return A,B
if __name__=='__main__':scan(*map(int,[a for a in sys.argv[1:] if not a.startswith('--')]),save='--save' in sys.argv)

