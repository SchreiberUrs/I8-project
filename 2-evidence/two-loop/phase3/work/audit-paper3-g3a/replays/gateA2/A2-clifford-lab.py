"""Exact linearized CJS Clifford bridge; conventions and scope in GATE-A2.md."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations

def sg(a,b):
    return (-1)**sum((b & ((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
def wedge(a,b):
    return None if a&b else (a|b,sg(a,b))
def dual(a):return a+5 if a<5 else a-5 if a<10 else 10
def accum(d,k,v):
    if v:
        d[k]=d.get(k,0)+v
        if not d[k]:del d[k]
def spinadd(*terms):
    d={}
    for scale,s in terms:
        for k,v in s.items():accum(d,k,scale*v)
    return d
@lru_cache(None)
def gamma_basis(a,m):
    if a==10:return (m,(-1)**m.bit_count())
    i=a%5; sign=(-1)**(m&((1<<i)-1)).bit_count()
    if a<5:return (m^(1<<i),2*sign) if m>>i&1 else None
    return None if m>>i&1 else (m|(1<<i),sign)
def gamma(a,s):
    out={}
    for m,v in s.items():
        z=gamma_basis(a,m)
        if z:accum(out,z[0],v*z[1])
    return out
@lru_cache(None)
def blade_basis(blade,m):
    if not blade:return {m:1}
    # Recursion for antisymmetrized Clifford multiplication.
    ids=[i for i in range(11) if blade>>i&1]; a=ids[0];rest=blade^(1<<a)
    out=gamma(a,blade_basis(rest,m))
    for j,b in enumerate(ids[1:]):
        if dual(a)==b:
            out=spinadd((1,out),(-(-1)**j,blade_basis(rest^(1<<b),m)))
    return out

def slash(blades,s):
    out={}
    for b,c in blades.items():
        for m,v in s.items():
            for n,w in blade_basis(b,m).items():accum(out,n,c*v*w)
    return out

def bil(s,t):
    out=0
    for m,a in s.items():
        n=31^m
        if n in t:
            k=m.bit_count();out+=a*t[n]*(-1)**(k*(k+1)//2)*sg(m,n)
    return out

def formcontract(c,a):
    out={}
    for m,v in c.items():
        if m>>a&1:out[m^(1<<a)]=v*(-1)**(m&((1<<a)-1)).bit_count()
    return out

def formwed_vec(p,c):
    out={}
    for a,u in p.items():
        for m,v in c.items():
            z=wedge(1<<a,m)
            if z:accum(out,z[0],u*v*z[1])
    return out

def q_even(p,eps,h,c):
    flux=formwed_vec(p,c);out={}
    fs=slash(flux,eps)
    for a in range(11):
        row={1<<b:v for (aa,b),v in h.items() if aa==a}
        # omega term = 1/4 slash(h^a wedge p), including intermediate gauge representatives.
        grav=spinadd((1,slash(row,slash({1<<b:v for b,v in p.items()},eps))),(-sum(v*p.get(dual(b),0) for (aa,b),v in h.items() if aa==a),eps))
        ff=slash(formcontract(flux,a),eps)
        s=spinadd((F(1,4),grav),(F(1,12),gamma(dual(a),fs)),(-F(1,4),ff))
        for m,v in s.items():out[a,m]=v
    return out

def q_odd(p,eps,psi):
    h={};c={};rows={a:{m:v for (aa,m),v in psi.items() if aa==a} for a in range(11)}
    for a in range(11):
        for b in range(11):
            val=F(1,4)*(bil(eps,gamma(dual(a),rows[b]))+bil(eps,gamma(dual(b),rows[a])))
            if val:h[a,b]=val
    for a,b,cidx in combinations(range(11),3):
        val=0
        for x,y,z,sign in ((a,b,cidx,1),(a,cidx,b,-1),(b,cidx,a,1)):
            blade=(1<<dual(x))|(1<<dual(y)); orient=1 if dual(x)<dual(y) else -1
            val+=sign*orient*bil(eps,slash({blade:1},rows[z]))
        if val:c[(1<<a)|(1<<b)|(1<<cidx)]=-F(1,4)*val
    return h,c

def charge(p,eps,state):
    parity,data=state
    return (0,q_odd(p,eps,data)) if parity else (1,q_even(p,eps,*data))

def eps_biv(i,j):
    out={31:1}
    for a in (i,j):
        out={m^(1<<a):v*(-1)**(m&((1<<a)-1)).bit_count() for m,v in out.items() if m>>a&1}
    return out

def plain(x):
    if isinstance(x,dict):return {str(k):plain(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [plain(v) for v in x]
    return str(x)
if __name__=='__main__':
    import json
    p={0:1};eps=eps_biv(4,1)
    cc={sum(1<<a for a in (1,2,3)):1}
    print('E->O',json.dumps(plain(q_even(p,eps,{},cc))))
    print('O->E',json.dumps(plain(q_odd(p,eps,{(2,0):1}))))
    # Eleven generators satisfy the Clifford relation exactly.
    for a in range(11):
      for b in range(11):
       for m in range(32):
        got=spinadd((1,gamma(a,gamma(b,{m:1}))),(1,gamma(b,gamma(a,{m:1})))); expected={m:2} if dual(a)==b else {}
        assert got==expected,(a,b,m,got)
    print('Clifford checks 3872 passed')

def eps_contract(i):
    return {31^(1<<i):(-1)**i}

def quintic_characteristic_bridge():
    # Q_code = r Q_CJS with r^2=-2; N and zero charges share this convention.
    # U1 is the ordered four zero-charge volume applied to the five vacua.
    eps=[{31:1}]+[eps_contract(i) for i in range(5)]+[eps_biv(4,i) for i in range(4)]
    hs=[{i:1} for i in range(4)]+[{i:-1 for i in range(4)}]
    vac=[{15^(1<<i):(-1)**i} for i in range(4)]+[{14:-1}]
    cycle=[1,2,3,0]
    local=[]
    for leg in range(5):
        pol={}
        pairs=[(i,j) for i in range(1,6) for j in range(6,10)] if leg<4 else [(0,i) for i in range(1,6)]
        for a,b in pairs:
            state=(0,({},vac[leg]))
            state=charge(hs[leg],eps[b],state)
            state=charge(hs[leg],eps[a],state)
            h,c=state[1]
            val=F(1,2)*h.get((cycle[leg],cycle[leg]),0) if leg<4 else -c.get((1<<4)|(1<<9)|(1<<10),0)
            if val:pol[(1<<a)|(1<<b)]=val
        local.append(pol)
    product={0:1}
    for pol in local:
        out={}
        for m,v in product.items():
            for n,w in pol.items():
                z=wedge(m,n)
                if z:accum(out,z[0],z[1]*v*w)
        product=out
    # Ten normalized charges supply r^10=-32.
    return local,product.get(1023,0)*(-32)

def state_sum(*terms):
    parity=terms[0][1][0]
    if parity:
        out={}
        for a,(_,data) in terms:
            for k,v in data.items():accum(out,k,a*v)
        return parity,out
    out=[{},{}]
    for a,(_,data) in terms:
        for j in range(2):
            for k,v in data[j].items():accum(out[j],k,a*v)
    return parity,tuple(out)

def edge_bridge():
    p={0:-1};s=(1,{(4,0):1})
    for eps in reversed([{31:1}]+[eps_contract(i) for i in range(1,5)]):s=charge(p,eps,s)
    # 2r for the normalized odd top state; r^5 for the five charges;
    # complement has an extra minus: -(2r^6)=+16.
    c=16*s[1][1].get(sum(1<<i for i in (6,7,8)),0)
    p={5:1};vac=(0,({}, {14:1}));eta={0:1};u=eps_contract(0)
    anti=state_sum((1,charge(p,eta,charge(p,u,vac))),(1,charge(p,u,charge(p,eta,vac))))
    # code-charge square is -2 times component-charge square.
    return c,state_sum((-2,anti))

@lru_cache(None)
def local_sequence(p_items,vac_items,eps_items,subset):
    p=dict(p_items)
    if not subset:return (0,({},dict(vac_items)))
    a=(subset & -subset).bit_length()-1
    before=local_sequence(p_items,vac_items,eps_items,subset^(1<<a))
    return charge(p,dict(eps_items[a]),before)

def exterior_product(polys):
    result={0:1}
    for pol in polys:
        out={}
        for m,v in result.items():
            for n,w in pol.items():
                z=wedge(m,n)
                if z:accum(out,z[0],z[1]*v*w)
        result=out
    return result

def top_form_read(h,c,a):
    val=0
    for i,u in h.items():
        for m,v in c.items():
            z=wedge(1<<i,m)
            if z:
                zz=wedge(z[0],1<<a)
                if zz and zz[0]==31:val+=u*v*z[1]*zz[1]
    return val

def cubic_bridge():
    hs=[{0:1},{1:1},{0:-1,1:-1}];vac={28:1}
    zeros=[eps_biv(p,r) for r in (2,3,4) for p in (0,1)]
    ez=tuple(tuple(e.items()) for e in zeros)
    polys=[]
    for leg,h in enumerate(hs):
        pol={}
        for mask in range(64):
            if mask.bit_count()%2:continue
            state=local_sequence(tuple(h.items()),tuple(vac.items()),ez,mask)
            val=top_form_read(h,state[1][1],2+leg)
            if val:pol[mask]=val
        polys.append(pol)
    top_norm=-8*exterior_product(polys).get(63,0)
    # top_norm = G/U0, where U0 all-form read det(e1,e2,e3,e4,e5)=1.
    eps=[{31:1}]+[eps_contract(i) for i in range(5)]+zeros
    et=tuple(tuple(e.items()) for e in eps)
    polys=[]
    # Einstein test x=(f2,e3,f3), so contractions pick upper (e2,f3,e3).
    slots=[1,7,2];drops=[1,5,1]
    for leg,h in enumerate(hs):
        pol={}
        for mask in range(4096):
            if mask.bit_count()%2:continue
            drop=2*(mask&1)+((mask>>1)&31).bit_count()
            if drop!=drops[leg]:continue
            state=local_sequence(tuple(h.items()),tuple(vac.items()),et,mask)
            val=F(1,2)*state[1][0].get((slots[leg],slots[leg]),0)
            if val:pol[mask]=val
        polys.append(pol)
    # 12 code charges give r^12=64.
    D=64*exterior_product(polys).get(4095,0)/top_norm
    return top_norm,D,[len(p) for p in polys]

def cubic_fourcreator_comparison():
    hs=[{0:1},{1:1},{0:-1,1:-1}]
    # Vacua with alpha=e5: h wedge omega=e1234.
    vacs=[{14:1},{13:-1},{14:-1}]
    et=tuple(tuple(eps_biv(4,i).items()) for i in range(4))
    polys=[]
    for leg,h in enumerate(hs):
        pol={}
        for mask in range(16):
            if mask.bit_count()%2:continue
            s=local_sequence(tuple(h.items()),tuple(vacs[leg].items()),et,mask)
            value=top_form_read(h,s[1][1],2+leg)
            if value:pol[mask]=value
        polys.append(pol)
    return 4*exterior_product(polys).get(15,0)

def eh_vertex(hs,xs):
    # Gamma-Gamma density for the standard Einstein scalar; formal derivatives p.
    n=11;pc=[{dual(i):v for i,v in h.items()} for h in hs]
    hc=[{(dual(a),dual(b)):u*v for a,u in x.items() for b,v in x.items()} for x in xs]
    hu=[{(a,b):u*v for a,u in x.items() for b,v in x.items()} for x in xs]
    gam=[]
    for p,h in zip(pc,hc):
        g={}
        for a in range(n):
          for b in range(n):
           for c in range(n):
            d=dual(a)
            v=F(1,2)*(p.get(b,0)*h.get((c,d),0)+p.get(c,0)*h.get((b,d),0)-p.get(d,0)*h.get((b,c),0))
            if v:g[a,b,c]=v
        gam.append(g)
    def quadratic(g1,g2,inv):
        ans=0
        for (mu,nu),v in inv.items():
          for a in range(n):
           for b in range(n):
            ans+=v*(g1.get((a,mu,b),0)*g2.get((b,nu,a),0)-g1.get((a,mu,nu),0)*g2.get((b,a,b),0))
        return ans
    eta={(i,dual(i)):1 for i in range(n)}
    if len(hs)==2:
        return quadratic(gam[0],gam[1],eta)+quadratic(gam[1],gam[0],eta)
    from itertools import permutations
    result=0
    for i,j,k in permutations(range(3)):
        g2={}
        for (a,d),v in hu[i].items():
            for (aa,b,c),w in gam[j].items():
                if aa==dual(d):accum(g2,(a,b,c),-v*w)
        result+=quadratic(g2,gam[k],eta)+quadratic(gam[k],g2,eta)
        result-=quadratic(gam[j],gam[k],hu[i])
    return result

def form_pair(c,ids):
    out=0;mask=0;sign=1
    for i in ids:
        z=wedge(mask,1<<dual(i))
        mask=z[0];sign*=z[1]
    return sign*c.get(mask,0)

def cubic_cs_bridge():
    hs=[{0:1},{1:1},{0:-1,1:-1}];vac={28:1}
    zeros=[eps_biv(p,r) for r in (2,3,4) for p in (0,1)]
    eps=[{31:1}]+[eps_contract(i) for i in range(5)]+zeros
    et=tuple(tuple(e.items()) for e in eps)
    tests=[(6,7,8),(5,2,3),(4,9,10)];drops=[0,4,3];polys=[]
    for leg,h in enumerate(hs):
        pol={}
        for mask in range(4096):
            if mask.bit_count()%2:continue
            drop=2*(mask&1)+((mask>>1)&31).bit_count()
            if drop!=drops[leg]:continue
            s=local_sequence(tuple(h.items()),tuple(vac.items()),et,mask)
            value=form_pair(s[1][1],tests[leg])
            if value:pol[mask]=value
        polys.append(pol)
    # archive cubic is minus the six-creator determinant generator.
    reduced_read=-64*exterior_product(polys).get(4095,0)
    from itertools import permutations
    cs=0
    for i,j,k in permutations(range(3)):
        fi={0:1}
        for a in tests[i]:fi=formwed_vec({a:1},fi)  # reverses three = minus; do uniformly
        fj={0:1}
        for a in tests[j]:fj=formwed_vec({a:1},fj)
        fk={0:1}
        for a in tests[k]:fk=formwed_vec({a:1},fk)
        fj=formwed_vec(hs[j],fj);fk=formwed_vec(hs[k],fk)
        out={}
        for a,u in fi.items():
          for b,v in fj.items():
           z=wedge(a,b)
           if z:
            for c,w in fk.items():
             zz=wedge(z[0],c)
             if zz:accum(out,zz[0],u*v*w*z[1]*zz[1])
        cs+=out.get(2047,0)
    # undo the three reversal signs.
    return reduced_read,-F(cs,6),[len(p) for p in polys]

def characteristic_read():
    from itertools import permutations
    # Curvature two-form Ri=(1/2)(e_i wedge f_cycle(i)) tensor Ai.
    cycle=[1,2,3,0];mats=[];two=[]
    for i,j in enumerate(cycle):
        mats.append({(i,j):1,(5+j,5+i):-1})
        two.append((1<<i)|(1<<(5+j)))
    def multiply(a,b):
        out={}
        for (i,j),v in a.items():
            for (jj,k),w in b.items():
                if j==jj:accum(out,(i,k),v*w)
        return out
    def trace(a):return sum(v for (i,j),v in a.items() if i==j)
    trace4=sum(trace(multiply(multiply(multiply(mats[a],mats[b]),mats[c]),mats[d])) for a,b,c,d in permutations(range(4)))
    trace22=sum(trace(multiply(mats[a],mats[b]))*trace(multiply(mats[c],mats[d])) for a,b,c,d in permutations(range(4)))
    mask=0;orientation=1
    for a in two+[(1<<4)|(1<<9)|(1<<10)]:
        z=wedge(mask,a);mask=z[0];orientation*=z[1]
    return trace4,trace22,orientation,F(orientation,16)*(trace4-F(trace22,4))



def restored_fourcreator_read(hs,vacs,testers,drops):
    et=tuple(tuple(e.items()) for e in ([{31:1}]+[eps_contract(i) for i in range(5)]+[eps_biv(4,i) for i in range(4)]))
    polys=[]
    for leg,h in enumerate(hs):
        pol={}
        for mask in range(1024):
            if mask.bit_count()%2:continue
            drop=2*(mask&1)+((mask>>1)&31).bit_count()
            if drop!=drops[leg]:continue
            s=local_sequence(tuple(h.items()),tuple(vacs[leg].items()),et,mask)
            kind,arg=testers[leg]
            value=F(1,2)*s[1][0].get((dual(arg),dual(arg)),0) if kind=='h' else form_pair(s[1][1],arg)
            if value:pol[mask]=value
        polys.append(pol)
    return -32*exterior_product(polys).get(1023,0)

def check_top_actions():
    p={0:1};count=0
    for i,j in combinations(range(5),2):
      eps=eps_biv(i,j);bmask=(1<<i)|(1<<j)
      for v in range(1,5):
        h,c=q_odd(p,eps,{(v,0):1});observed={m:-4*a for m,a in c.items()}
        z=wedge(bmask,1<<v);expected={} if z is None else {z[0]:z[1]}
        # Terms containing the momentum are pure gauge and project to zero.
        observed={m:a for m,a in observed.items() if not m&1};expected={m:a for m,a in expected.items() if not m&1}
        assert not h and observed==expected,(i,j,v,observed,expected)
        count+=1
      for ids in combinations(range(1,5),3):
        mask=sum(1<<i for i in ids);alpha=[top_form_read(p,{mask:1},a) for a in range(5)]
        ps=q_even(p,eps,{}, {mask:1});observed={a:F(v,2) for (a,s),v in ps.items() if s==0 and a!=0}
        assert all(s==0 for a,s in ps)
        expected={}
        accum(expected,j,alpha[i]);accum(expected,i,-alpha[j]);expected.pop(0,None)
        assert observed==expected,(i,j,ids,observed,expected)
        count+=1
    return count


def hcc_action_read():
    # For traceless h=x tensor x, variation of -|F|^2/2 gives
    # <i_x F2, i_x F3>. Forms have upper indices in the Witt frame.
    flux2=formwed_vec({1:1},{28:1})
    flux3=formwed_vec({0:-1,1:-1},{(1<<7)|(1<<8)|(1<<9):1})
    left=formcontract(flux2,1);right=formcontract(flux3,1)
    return sum(v*form_pair(right,[i for i in range(11) if m>>i&1]) for m,v in left.items())


def reverse_edge_bridge():
    # Right top even state has alpha=e5 at right momentum -e1.
    state=(0,({}, {14:-1}))
    for eps in reversed([{31:1}]+[eps_contract(i) for i in range(1,5)]):
        state=charge({0:-1},eps,state)
    assert state==(1,{(9,30):F(1)})
    # On transverse gamma-traceless states the kinetic operator is
    # -B slash(h). Invert slash(e1)=2 i_1 on the right spinor.
    lifted={31:F(1,2)}
    assert gamma(0,lifted)=={30:1}
    # Left top odd state 2r e5, five normalized charges r^5,
    # complementary-volume minus: -2r^6 = +16.
    return -16*bil({0:1},lifted)


def fourpoint_pole_bridge():
    # Exact conserved null quartet on t=(p1+p3)^2=0; s=2, u=-2.
    ps=[{0:1},{5:1,6:-1},{1:1},{0:-1,1:-1,5:-1,6:1}]
    vs=[{2:1},{2:1},{7:2},{7:2}]
    def dot(x,y):return sum(a*y.get(dual(i),0) for i,a in x.items())
    def add(x,y):
        out=dict(x)
        for i,a in y.items():accum(out,i,a)
        return out
    def mat(p,v):
        out={}
        for a,x in p.items():
            for b,y in v.items():
                accum(out,(a,dual(b)),x*y);accum(out,(b,dual(a)),-x*y)
        return out
    def mul(a,b):
        out={}
        for (i,j),v in a.items():
            for (jj,k),w in b.items():
                if j==jj:accum(out,(i,k),v*w)
        return out
    mats=[mat(p,v) for p,v in zip(ps,vs)]
    def traceword(*ids):
        m=mats[ids[0]]
        for i in ids[1:]:m=mul(m,mats[i])
        return sum(v for (a,b),v in m.items() if a==b)
    t8=8*sum(traceword(*ids) for ids in ((0,1,2,3),(0,2,1,3),(0,2,3,1)))
    t8-=2*sum(traceword(a,b)*traceword(cc,d) for a,b,cc,d in ((0,1,2,3),(0,2,1,3),(0,3,1,2)))
    assert all(dot(p,p)==0 for p in ps)
    assert all(sum(p.get(i,0) for p in ps)==0 for i in range(11))
    s=dot(add(ps[0],ps[1]),add(ps[0],ps[1]));u=-s
    K4=F(24,192*16)*t8*t8
    # Cubic normalization on the transverse internal polarization f1-f2.
    current_test=eh_vertex([ps[0],ps[2],{0:-1,1:-1}],[vs[0],vs[2],{5:1,6:-1}])
    wleft=add(ps[0],{i:-a for i,a in ps[2].items()})
    wright=add(ps[1],{i:-a for i,a in ps[3].items()})
    assert current_test==-F(1,2)*dot(wleft,{5:1,6:-1})**2
    # Both conserved currents are -w tensor w /2. Inverse kinetic =2.
    einstein_residue=-F(1,2)*dot(wleft,wright)**2
    reference_residue=K4/(s*u)
    return dict(s=s,t8=t8,K4=K4,cubic_current_test=current_test,
                einstein_residue=einstein_residue,reference_residue=reference_residue,
                t0=einstein_residue/reference_residue)
