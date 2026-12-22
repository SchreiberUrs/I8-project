"""Push the whole symmetric quotient through the relative projective fibre before doing symplectic Bott."""
import five_plane_boundary_jet as jets
import five_plane_rank_four_ideal as ideals
from five_plane_boundary_jet import *
from unittest.mock import patch
@cache
def relative(i,u):
    xx=[u+5,4,3,2,1,-i]
    if len(set(xx))<6:return []
    l=sum(xx[a]<xx[b] for a in range(6) for b in range(a+1,6));A=Counter()
    for h in range(1+int(i>0)):
        d=u-h;pos=d>=0
        if not pos and d>-6:continue
        v=d if pos else -6-d
        for a in range(v//2+1):
            z=(v-a,)*2+(a,)*2
            if not pos:z=tuple(-t-3 for t in reversed(z))
            for zz,m in combine(z,i-h):A[zz]+=(-1)**(l+h+int(not pos))*m
    assert all(t>=0 for t in A.values()) and any(A.values()),(i,u,l,A)
    return [(l,zz,m) for zz,m in A.items() if m]
def listing(n,ideal,adjust=0):
    mod=ideals if ideal else jets;r=n-6;t=r-int(not ideal);out=[]
    for beta in partitions(n-4,4):
        if sum(beta)%2:continue
        b=beta[0];k0=4+b
        while k0<13 and not mod.boundary(beta,k0):k0+=1
        k0=max(0,k0-adjust);extra=k0-4-b;d=12+int(ideal)-2*b-2*extra
        for i in range(t+1):
            for k in range(n):
                for l,z,m in relative(i,d-k):
                    x=bott(tuple(q+b-3+extra for q in z),beta)
                    if x is None:continue
                    level=x[0]+l-i-k
                    if level<=1:out.append((beta,i,0,k,m,level,x[1]))
    return out
def run(save):
    allres=[]
    for ideal,src,mod in ((False,'five-plane-boundary-jet.json',jets),(True,'five-plane-rank-four-ideal.json',ideals)):
        rs=[]
        for ar in load(ROOT/src)['arities']:
            n=ar['n'];old={tuple(v['beta']):v for v in ar['cells']};best={b:[v['lower'],v['upper']] for b,v in old.items()};checks=[]
            for adjust in (0,1,2):
                with patch.object(mod,'enumerate_terms',lambda n:listing(n,ideal,adjust)):rec=mod.compute(n)
                recmap={tuple(v['beta']):v for v in rec['cells']};checks.append([adjust,sum(v['upper'] for v in rec['cells'])])
                for b,(l,u) in best.items():
                    v=recmap.get(b,dict(lower=0,upper=0));best[b]=[max(v['lower'],l),min(v['upper'],u)];assert best[b][0]<=best[b][1]
            rs.append(dict(n=n,checks=checks,cells=[dict(beta=b,lower=l,upper=u) for b,(l,u) in best.items() if u]))
            print(ideal,n,checks,'best',sum(v[0] for v in best.values()),sum(v[1] for v in best.values()),flush=True)
        allres.append(dict(ideal=ideal,arities=rs))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'five_plane_boundary_jet.py',ROOT/'five_plane_rank_four_ideal.py',ROOT/'five-plane-boundary-jet.json',ROOT/'five-plane-rank-four-ideal.json')},results=allres)
    if save:(ROOT/'five-plane-relative-bott.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
