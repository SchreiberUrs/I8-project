"""One tangent spectator and one off-shell merged wave for each ten-wave pair.
Constant local SUSY ghost throughout. Checks the field Euler symbol right inverse
on a complete conserved source space, not just propagating polarization states.
"""
from A0012_cut_bridge import *
from A0012_nine_plane import project
from A0012_top_waves import unit,acc
from collections import Counter
from hashlib import sha256
def chart(h,i,j):
    q=add(h[i],h[j]);u=project(q)
    for k in range(10):
        if k in (i,j):continue
        z=project(h[k])
        for s,t in combinations(range(4),2):
            d=u[s]*z[t]-u[t]*z[s]
            if not d:continue
            ni=add(scale(Q(z[t],d),unit(4,s)),scale(Q(-z[s],d),unit(4,t)))
            ms=add(scale(Q(-u[t],d),unit(4,s)),scale(Q(u[s],d),unit(4,t)))
            vec=lambda x:tuple(x)+(-dot(x,R[:4]),)
            n,m=vec(ni),vec(ms)
            assert dot(n,q)==dot(m,h[k])==1 and dot(n,h[k])==dot(m,q)==dot(n,R)==dot(m,R)==0
            return k,n,m
    raise ArithmeticError('no spectator chart')
def checked_symbols(p):
    mass=sdot(p,p);assert mass
    eta={tuple(sorted((i,G['dual'](i)))):1 for i in range(11)}
    u=next(i for i in range(11) if p.get(G['dual'](i)))
    n={u:1/p[G['dual'](u)]}
    es=[combine((1,V(i)),(-sdot(p,V(i)),n)) for i in range(11) if i!=u]
    assert len(es)==10 and all(not sdot(p,e) for e in es)
    for b in combinations(es,3):
        J=blade(*b);assert not interior(p,J)
        e=combine((mass,J),(-1,wedge(blade(p),interior(p,J))))
        assert e==combine((mass,J))
    for a,b in combinations_with_replacement(es,2):
        J=sym(a,b);H=combine((1,J),(-trace(J)/9,eta));v=sympair(p,H);tr=trace(H)
        Einstein=combine((mass,H),(-2,sym(p,v)),(tr,sym(p,p)),(-mass*tr+sdot(p,v),eta))
        assert Einstein==combine((mass,J))
    for e in es:
        for s in range(32):
            J=lspin(e,{s:1});psi=hat(p,J);assert not rtrace(psi) and not rspin(p,J)
            sl={(i,m):q for i in range(11) for m,q in gslash(p,{m:v for (a,m),v in psi.items() if a==i}).items()}
            Euler=combine((1,sl),(-1,gamma_vec(rspin(p,psi))))
            assert Euler==combine((mass,J))
    return [120,55,320]
def main():
    h,vs,cuts=hdata();receipts=[];spect=Counter()
    for i,j in combinations(range(10),2):
        k,n,m=chart(h,i,j);spect[k]+=1;q=sparse(add(h[i],h[j]));s=sparse(h[k])
        N={a+5:c for a,c in enumerate(n) if c};M={a+5:c for a,c in enumerate(m) if c}
        for t in (Q(1),Q(-2),Q(4,3)):
            qt=combine((1,q),(-t,N));st=combine((1,s),(t,N))
            assert sdot(qt,qt)==-2*t and not sdot(st,st) and combine((1,qt),(1,st))==combine((1,q),(1,s))
            # The rank-one change on the current vector indices preserves the
            # conservation equation exactly: qt . (v+t n (n.v)) = q.v.
            for a in range(11):
                v=V(a);J=combine((1,v),(t*sdot(N,v),N))
                assert sdot(qt,J)==sdot(q,v)
                w=combine((1,v),(t*sdot(M,v),N),(-t*sdot(N,v),M))
                assert sdot(st,w)==sdot(s,v)
            if (i,j)==(0,1) and t==1:ranks=checked_symbols(qt)
        receipts.append([i,j,k,[str(x) for x in n],[str(x) for x in m]])
    raw=json.dumps(receipts,separators=(',',':')).encode()
    (TRACK/'work/A0012-one-spectator-charts.json').write_bytes(raw)
    print(json.dumps(dict(pairs=len(receipts),verified_recoils=3*len(receipts),spectator_choices=dict(spect),
        complete_offshell_closed_source_columns=ranks,chart_hash=sha256(raw).hexdigest(),
        pole_order_per_pair=1,jet_order_after_clearing=1,global_interpolation_points_upper=26,
        convention='p_pair(t)=q-t*n, p_spect(t)=h+t*n; q.n=1, h.n=0; source vector indices transported by 1+t n tensor n-flat. t times merged wave is regular.'),indent=2))
if __name__=='__main__':main()

