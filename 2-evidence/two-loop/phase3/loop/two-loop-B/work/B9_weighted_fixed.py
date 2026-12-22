"""Independent exact replay in one fixed H9. Rotate full tensors and spinors first.
Compute contracted fields as actual alternating two-form matrices and full Clifford products.
"""
from B8_nine_plane_d9 import W,PUB,PACK,ZipFile,sha256,json,mat_normal,Q
from B8_plane_reconstruct import E,J,gamma,Mat,axis,eye,join,column,fmpq
from B9_plane_contact import sample
from pathlib import Path
from functools import cache
from itertools import combinations
from time import monotonic
import runpy
GATE=PUB/'2-evidence/two-loop/gateA/A2-clifford-lab.py'
G=runpy.run_path(str(GATE))
SEP=PACK.parents[2]/'order3-centered-separation/order3-centered-separation.zip'
D2=PACK.parents[2]/'order3-diagnostics/D2-audit.zip'
basis5=[tuple(int(i==j) for i in range(5)) for j in range(5)]
B=Mat([[int(G['bil']({i:1},{j:1})) for j in range(32)] for i in range(32)])
assert B.transpose()==-B
def v11(t):return Mat(11,1,list(t)+[0]*(11-len(t)))
def spair(v,w):return (v.transpose()*J*w)[0,0]
def refl(w):return eye(11)-2*w*w.transpose()*J/spair(w,w)
def cform(h,j):
    nu={}
    for a,d in enumerate(h):
        if d:nu[31^(1<<a)]=(-1)**a*d
    return G['formcontract'](nu,j)
def flatten(A):
    return Mat(55,1,[A[i,j] for i,j in combinations(range(11),2)])
def lin(c):
    return tuple((i,v) for i,v in enumerate(c) if v)
def native(x):return fmpq(str(x))
def main():
    tm=monotonic()
    with ZipFile(PACK) as zz: chart=json.loads(zz.read('d9-ordinary-cut-coverage.json'))['geometries'][0]
    with ZipFile(SEP) as zz: specs=json.loads(zz.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as zz: wt=list(map(int,json.loads(zz.read('d2-source-only-dual.json'))['raw_integer_covector']))
    h,_,b=sample(chart,0)
    n=mat_normal(h,b);f=v11(n[:5]);v=v11([0]*5+list(n[5:]))
    s=1/spair(f,v);N=f+s*v;m=E[4]+E[9];e0=E[10]
    if spair(N,m)==2:N=-N
    w=N-m;v0=E[0]+spair(w,w)*E[5]/2
    R=refl(v0)*refl(w);S=gamma(v0)*gamma(w)/spair(w,w)
    assert R*N==m and R.transpose()*J*R==J and S.transpose()*B*S==B
    assert all(gamma(R*x)*S==S*gamma(x) for x in E)
    n0=[next(i for i,v in enumerate(x) if v) for x in h]
    shears=[];spins=[];P=[]
    for i,orig in enumerate(h):
        x=E[5+n0[i]]/orig[n0[i]]
        y=s*v11([0]*5+list(b[i]))
        g=R*(eye(11)+(y*x.transpose()-x*y.transpose())*J)
        sh=S*(eye(32)+gamma(y)*gamma(x)/2)
        assert all(gamma(g*t)*sh==sh*gamma(t) for t in E)
        p=g*v11(orig);assert spair(p,m)==spair(p,e0)==spair(p,p)==0
        shears.append(g);spins.append(sh);P.append(p)
    gh=S*axis(32,0);du=[R*E[5+i] for i in range(5)];gd=[gamma(z) for z in du]
    gp=list(map(gamma,P));gm=gamma(m);ge=gamma(e0)
    mass=[[spair(x,y) for y in P] for x in P]
    H=(1,3,5,9,17,3);labels=(0,0,0,0,0,2)
    neg=[axis(32,31)]+[axis(32,31^(1<<j))*(-1)**j for j in range(5)]
    hard=Mat([[(-a.transpose()*B*gamma(v11(h[i]))*axis(32,z)/2)[0,0] for i,z in zip(labels,H)] for a in neg])
    assert hard.det()==1
    @cache
    def spinwave(i,j):
        if i in (0,2):
            state=(0,({}, {v<<5:k for v,k in cform(h[i],j).items()}))
            for k,mask in zip(labels,H):
                if k==i:state=G['charge']({a:y for a,y in enumerate(h[i]) if y},{mask:1},state)
            assert state[0]
            raw=state[1]
        else:
            x=list(basis5[j]);x[4]=-Q(h[i][j],h[i][4])
            raw={(a+5,31^(1<<t)):v*hh*(-1)**t for a,v in enumerate(x) for t,hh in enumerate(h[i]) if v*hh}
        psi=Mat(11,32)
        for key,v in raw.items():psi[key]=native(v)
        ref=E[5+n0[i]]/h[i][n0[i]]
        psi=(eye(11)-v11(h[i])*ref.transpose()*J)*psi
        out=shears[i]*psi*spins[i].transpose()
        assert P[i].transpose()*J*out==Mat(1,32) and out*gp[i].transpose()==Mat(11,32)
        normal=out.transpose()*J*m;extra=out.transpose()*J*e0
        ph=(gh.transpose()*B*(gm*normal/2+ge*extra))[0,0]/2
        return normal,extra,ph
    @cache
    def components(i,j):
        return [(tuple(t for t in range(5) if mask>>t&1),c) for mask,c in cform(h[i],j).items()]
    @cache
    def flux(i,j):
        C=Mat(32,32)
        for (a,b,c),x in components(i,j):C+=x*gd[a]*gd[b]*gd[c]
        # p is transverse to C, hence full antisymmetrization of p times C equals this product.
        assert gp[i]*C==-C*gp[i]
        return gp[i]*C
    @cache
    def two(f,i,j):
        A=Mat(11,11)
        for ids,v in components(i,j):
            vs=[P[i]]+[du[a] for a in ids]
            assert all(spair(e0,z)==0 for z in vs)
            nm=[spair(m,z) for z in vs];q=[spair(P[f],z) for z in vs]
            for c,d in combinations(range(4),2):
                weight=v*(-1)**(c+d-1)*(nm[c]*q[d]-nm[d]*q[c])
                if weight:
                    x,y=[vs[k] for k in range(4) if k not in (c,d)]
                    A+=weight*(x*y.transpose()-y*x.transpose())
        return flatten(A),flatten(J*A*J).transpose()
    @cache
    def pair(f,i,a,j,b):
        return (two(f,i,a)[1]*two(f,j,b)[0])[0,0]/2
    @cache
    def vtx(f,i,a,j,b,k,c):
        x,e,_=spinwave(i,a);y,e1,_=spinwave(j,b)
        M=B*gp[f]*flux(k,c)*gp[f];assert M.transpose()==-M
        return ((x.transpose()*M*y-y.transpose()*M*x)[0,0]/2+
                (e.transpose()*M*e1-e1.transpose()*M*e)[0,0])*mass[f][k]**2
    @cache
    def uu(f,left,right):
        i,a=left;j,b=right
        return sum(x*y*pair(f,i,s,j,t) for s,x in a for t,y in b)
    @cache
    def match(f,forms):
        if not forms:return 1
        return sum(uu(f,forms[0],forms[j])*match(f,forms[1:j]+forms[j+1:]) for j in range(1,len(forms)))
    @cache
    def vv(f,r,u,v):
        i,a=r;j,b=u;k,c=v
        return sum(x*y*z*vtx(f,i,s,j,t,k,w) for s,x in a for t,y in b for w,z in c)
    def trace(raw):
        out=fmpq(0);legs=[(i,lin(a)) for i,a in enumerate(raw)]
        for o in (0,1):
            odd=(0,2,8+o)
            for d in range(4):
                inp=legs+[(8,((d,1),)),(9,((d,1),))]
                forms=tuple(v for v in inp if v[0] not in odd)
                for at,f in enumerate(odd):
                    phi=sum(spinwave(f,a)[2]*x for a,x in inp[f][1])
                    if not phi:continue
                    i,j=[inp[z] for z in odd if z!=f]
                    out+=(-1)**(at+o)*phi*sum(vv(f,i,j,k)*match(f,forms[:u]+forms[u+1:]) for u,k in enumerate(forms))
        return out
    compare=W/'B9-weighted-contact.json';control=json.loads(compare.read_bytes())
    total=fmpq(0);nactive=0
    for i,(fixture,k) in enumerate(zip(specs,wt)):
        if k:
            v=trace(fixture[2])*k
            assert v==native(control['per_fixture'][i]),i
            total+=v;nactive+=bool(v)
        if i%32==0:print(i,nactive,round(monotonic()-tm,1),flush=True)
    total/=8
    assert total==native(control['weight_sum']) and total
    dst=W/'B9-weighted-fixed.json'
    dst.write_text(json.dumps(dict(fixed_normal='e5+f5 within Witt ten; unpaired 11th unit',radius=str(s),
        independent_tensor_sum=str(total),all_262_equal=True,nonzero_summands=nactive,spin_checks=11*11,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),compare,PACK,SEP,D2,GATE,W/'B8_plane_reconstruct.py',W/'B9_plane_contact.py')}),
        separators=(',',':'))+'\n')
    print('exact fixed nine-plane replay',nactive,sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
