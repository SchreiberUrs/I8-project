"""Reconstruct a charged spinor through two bosonic Killing variations, then verify both inverse Ward maps, including diffeomorphisms acting on neutral flux."""
from charged_killing_homotopy import *

def even_variation(z,cur,eps,lam,E,F,mom):
    q,H,C,_,_=cur[z];out=defaultdict(Q)
    inc(out,G['q_even'](vec(q),eps,H,C))
    for i,e in enumerate(E):
        zi=sub(z,e)
        if zi not in cur:continue
        qi,A,c,_,_=cur[zi]
        if lam[i] and (A or c):inc(out,G['q_even'](vec(qi),lam[i],A,c))
        if A:
            inc(out,fluxT(hact(A,F[i]),eps),-Q(1,2))
            if lam[i]:
                hp=clean({a:sum(A.get((a,b),0)*mom[i][r.dual(b)] for b in range(11)) for a in range(11)})
                inc(out,{(a,m):v*x for a,v in hp.items() for m,x in lam[i].items()},-Q(1,2))
        for j,ej in enumerate(E):
            zij=sub(zi,ej)
            if lam[j] and zij in cur and cur[zij][1]:inc(out,fluxT(hact(cur[zij][1],F[i]),lam[j]),-Q(1,2))
    return clean(out)

def velocity(k,q,A,isfree):
    if isfree:
        n=hc.screen(k)+(0,)*6
    else:
        sq=dot(q,q);assert sq
        n=tuple(q[r.dual(i)]/sq for i in range(11))
    na=tuple(sum(t*A.get((i,j),0) for i,t in enumerate(n)) for j in range(11))
    nna=sum(t*x for t,x in zip(n,na))/2
    return tuple(x-y*nna for x,y in zip(na,q))

def rotate_spin(k,s0,rho):
    rotor={1<<(5+i)|1<<9:Q(x,2) for i,x in enumerate(rho) if x}
    A=defaultdict(Q)
    for a in range(11):
        row={m:v for (i,m),v in s0.items() if i==a}
        if not row:continue
        val=sums((1,row),(1,G['slash'](rotor,row)))
        for b,t in upper_pull({1<<a:1},rho).items():
            for m,x in val.items():A[b.bit_length()-1,m]+=t*x
    return clean(A)

def solve_spin(idx,ori,axis,cap):
    path=hc.HERE/'clebsch-regular-detector.json'
    assert sha256(path.read_bytes()).hexdigest()=='da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e'
    for ref,pin in hc.PINS.items():assert sha256(ref.read_bytes()).hexdigest()==pin
    d=json.loads(path.read_text());rho=d['charged_recoil']['covector']
    partner=solve(idx,ori,axis,cap,d,True)
    sid=9-ori;k=hc.geom()[sid];s0=oldspin(hc.exceptional(ori,axis)[sid][1]);E0={0:Q(1)};eta=spinor_old(1)
    h,c=physical(k,*G['q_odd'](vec(k),eta,s0));assert not h
    assert upper_pull(c,rho)==c
    zero=(0,)*6;bottom={z:(entry[0],{},c if z==zero else {},{},{}) for z,entry in partner.items()}
    E=[tuple(int(k==i or k==3+j) for k in range(6)) for i,j in product(range(3),repeat=2)]
    W=list(fields(d,idx));mom=[h+(0,)*6 for h,c0 in W];F=[wedge(h,c0) for h,(_,c0) in zip(mom,W)]
    lam=[sums((Q(1,4),G['slash'](c0,E0))) for _,c0 in W];no=[{} for _ in E]
    q0=partner[zero][0];mu=Q(q0[5],64);assert mu
    spin={};ug=[{},{}];cnt=Counter()
    for z in partner:
        q=partner[z][0];degree=sum(z[:3])
        R=sums((1/mu,even_variation(z,partner,eta,no,E,F,mom)),(1/mu,even_variation(z,bottom,E0,lam,E,F,mom)))
        spin[z]=R
        if z==zero:
            want=rotate_spin(k,s0,rho);D=sums((1,R),(-1,want))
            n=hc.screen(k);ss={m:sum(n[i]*D.get((i,m),0) for i in range(5)) for m in range(32)}
            assert not sums((1,D),(-1,{(i,m):x*y for i,x in enumerate(q) if x for m,y in ss.items() if y}))
        cnt[degree,'spin']+=bool(R)
        for t,(eps,ls,target) in enumerate(((E0,lam,partner),(eta,no,bottom))):
            a,b=G['q_odd'](vec(q),eps,R)
            for i,e in enumerate(E):
                zi=sub(z,e)
                if ls[i] and zi in spin and spin[zi]:
                    h0,c0=G['q_odd']({},ls[i],spin[zi])
                    a=sums((1,a),(1,h0));b=sums((1,b),(1,c0))
            hd=sums((1,a),(-1,target[z][1]));v=velocity(k,q,hd,z==zero)
            hres=sums((1,hd),(-1,{(i,j):x*v[j]+v[i]*y for i,x in enumerate(q) for j,y in enumerate(q)}))
            assert not hres,('metric',degree,t,z,next(iter(hres.items()),None))
            ug[t][z]=v;delta=sums((1,b),(-1,target[z][2]))
            for i,e in enumerate(E):
                zi=sub(z,e)
                if zi in ug[t]:
                    u=ug[t][zi]
                    delta=sums((1,delta),(-1,div(u,F[i])))
            assert not wedge(q,delta),('form',degree,t,z,next(iter(wedge(q,delta).items()),None))
            cnt[degree,'diffeo'+str(t)]+=any(v);cnt[degree,'gaugeform'+str(t)]+=bool(delta)
    print('reconstructed spin; eps and eta bosonic returns modulo complete background gauges: [spin, eps diffeo, eps form, eta diffeo, eta form] by degree',
          [[cnt[i,name] for name in ('spin','diffeo0','gaugeform0','diffeo1','gaugeform1')] for i in range(cap+1)],flush=True)
    return spin
if __name__=='__main__':
    import sys
    solve_spin(*map(int,sys.argv[1:5]))

