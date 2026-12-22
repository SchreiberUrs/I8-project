"""A local nine-plane density tested on the actual six-charge released D9 tensor.
Three copies of (i_p i_N F, i_p i_N F), six p's from the single normal metric trace;
one further F in a Clifford bilinear of two internal gravitini.
"""
from B9_plane_contact import Q,dot,sample,cofactor
from B8_nine_plane_d9 import W,PUB,PACK,sha256,json,ZipFile,fmpz_mat,canonical,inner
from B9_mixed_jet import U,det,add
from pathlib import Path
from functools import cache
from itertools import combinations
from fractions import Fraction
from math import prod
import runpy,sys
GATE=PUB/'2-evidence/two-loop/gateA/A2-clifford-lab.py'
G=runpy.run_path(str(GATE))
SEPDIR=PACK.parents[2]
SEP=SEPDIR/'order3-centered-separation/order3-centered-separation.zip'
D2=SEPDIR/'order3-diagnostics/D2-audit.zip'
E2=list(combinations(range(5),2))
zero5=(0,)*5
def scale(k,v):return tuple(k*x for x in v)
def sp(v):return {i:z for i,z in enumerate(v) if z}
def addspin(*terms):return G['spinadd'](*terms)
def slash(v,s):
    return addspin(*[(x,G['gamma'](i,s)) for i,x in enumerate(v) if x])
def iota(v,z):
    return addspin(*[(x,G['formcontract'](z,j)) for j,x in enumerate(v) if x])
def form(h,a):
    return {m<<5:c for m,c in iota(a,iota(h,{31:1})).items()}
def coeffs(h,j):
    if j<5:return [h[j]]+[0]*5
    a,b=E2[j-5]
    return [0]+[-h[a] if k==b else h[b] if k==a else 0 for k in range(5)]
def hard_slots(h):
    pick=[];cols=[];rank=0
    for i in (0,2):
        for j in range(15):
            col=coeffs(h[i],j);n=fmpz_mat(cols+[col]).rank()
            if n==rank:continue
            pick.append((i,(1<<j) if j<5 else sum(1<<t for t in E2[j-5])))
            cols.append(col);rank=n
    assert rank==6
    return pick,int(fmpz_mat(cols).det())
def files():
    with ZipFile(PACK) as f:
        src=json.loads(f.read('d9-ordinary-cut-coverage.json'))['geometries'][0]
    with ZipFile(SEP) as f:data=json.loads(f.read('compact-fixed-reference-tests.json'))
    with ZipFile(D2) as f:dual=json.loads(f.read('d2-source-only-dual.json'))
    assert data['labels']==dual['spectrum']
    return src,data['fixtures'],tuple(map(int,dual['raw_integer_covector']))
def graph(h,b):
    h=tuple(map(tuple,h));b=tuple(map(tuple,b));N=canonical(cofactor([list(x) for x in h],[list(x) for x in b]))
    D=inner(N,N);assert D
    p=tuple(x+y for x,y in zip(h,b))
    assert all(inner(z,N)==inner(z,z)==0 for z in p)
    m=tuple(tuple(inner(x,y) for y in p) for x in p);hard,det_h=hard_slots(h)
    @cache
    def ferm(i,a):
        if i<8:
            state=(0,({},form(h[i],a)))
            for j,mask in hard:
                if i==j:state=G['charge'](sp(h[i]),{mask:1},state)
            assert state[0]==1
            psi=state[1]
        else:
            assert not dot(h[i],a)
            nu=iota(h[i],{31:1})
            psi={(j+5,k):x*c for j,x in enumerate(a) for k,c in nu.items() if x*c}
        j=next(j for j,x in enumerate(h[i]) if x)
        n=scale(Q(1,h[i][j]),U[j])
        def spin(s):
            return addspin((1,s),(Q(1,2),slash(zero5+b[i],slash(zero5+n,s))))
        val=[N[5+k]+n[k]*dot(N[:5],b[i])-b[i][k]*dot(N[:5],n) for k in range(5)]
        val+=list(N[:5])+[0]
        def contract(v):
            return spin(addspin(*[(v[k],{t:c}) for (k,t),c in psi.items() if v[k]]))
        nm=contract(val);e0=contract([0]*10+[1])
        gh=(Q(G['bil']({0:1},slash(N,nm)),D)+G['bil']({0:1},G['gamma'](10,e0)))*Q(1,2)
        return nm,e0,gh
    @cache
    def flux(i,a):
        return G['formwed_vec'](sp(p[i]),form(h[i],a))
    @cache
    def pair(f,i,a,j,c):
        # Both two-form indices contract through the ambient metric. The contractions
        # are already tangential to each normal that appears in this bottom sector.
        di=det(h[i],a,N[:5],h[f],h[j]);dj=det(h[j],c,N[:5],h[f],h[i])
        return -Q(di*dj,D)
    @cache
    def match(f,labels):
        if not labels:return Q(1)
        i,a=labels[0]
        return sum(pair(f,i,a,j,c)*match(f,labels[1:l]+labels[l+1:]) for l,(j,c) in enumerate(labels[1:],1))
    @cache
    def vertex(f,k,a,i,ai,j,aj,word):
        X=flux(k,a)
        def slot(i,ai,j,aj):
            d={'f':f,'k':k,'i':i,'j':j}
            lhs=ferm(i,ai);rhs=ferm(j,aj)
            def operate(v):
                for c in reversed(word):
                    v=G['slash'](X,v) if c=='F' else slash(p[d[c]],v)
                return v
            return Q(G['bil'](lhs[0],operate(rhs[0])),D)+G['bil'](lhs[1],operate(rhs[1]))
        # For the simple word the bilinear is alternating by charge conjugation.
        if word=='F':return 2*slot(i,ai,j,aj)
        return slot(i,ai,j,aj)-slot(j,aj,i,ai)
    def orient(pols,ori,jaxis,word,scalar='fk'):
        z=8+ori;pp=tuple(tuple(a)+(0,) for a in pols)+(U[jaxis],U[jaxis])
        pp=list(pp);pp[z]=add(U[jaxis],scale(-Q(h[z][jaxis],h[z][4]),U[4]))
        odd=(0,2,z);forms=[(i,a) for i,a in enumerate(pp) if i not in odd]
        answer=0
        for loc,f in enumerate(odd):
            phi=ferm(f,pp[f])[2]
            if not phi:continue
            i,j=(v for v in odd if v!=f);s=0
            for t,(k,a) in enumerate(forms):
                a0=match(f,tuple(forms[:t]+forms[t+1:]))
                if not a0:continue
                u=vertex(f,k,a,i,pp[i],j,pp[j],word)
                if not u:continue
                mass_prod={'fk':m[f][k],'ij':m[i][j],'fi+fj':m[f][i]+m[f][j]}[scalar]**((7-len(word))//2)
                s+=u*a0*mass_prod
            answer+=(-1)**loc*phi*s
        return answer
    return orient,hard,det_h,N
def main():
    src,fixtures,ww=files()
    h,_,b=sample(src,0)
    words=sys.argv[1:] or ['F','fjF','fFf','fjFif','fjFi','jfiFijf']
    words=[w for w in words if w.count('F')==1 and len(w)%2==1 and len(w)<=7]
    orient,hard,de,N=graph(h,b)
    print('hard labels/determinant',hard,de,'normal',N,flush=True)
    for word in words:
        raw=fixtures[0][2]
        vals=[orient(raw,k,j,word) for k in (0,1) for j in range(4)]
        print(word,'control',[str(v)[:23] for v in vals],flush=True)
    if '--full' not in sys.argv:return
    target=next(w for w in words if any(orient(fixtures[0][2],k,j,w) for k in (0,1) for j in range(4)))
    sc=graph(h,[scale(2,a) for a in b])[0]
    controls=[]
    for k in (0,1):
        for j in range(4):
            one=orient(fixtures[0][2],k,j,target);two=sc(fixtures[0][2],k,j,target)
            if one:controls.append(str(two/one))
            assert two==one,(k,j, str(two/one))
    terms=[];occupied=0
    for it,(fixture,weight) in enumerate(zip(fixtures,ww)):
        if not weight:terms.append('0');continue
        v=sum((-1)**k*orient(fixture[2],k,j,target) for k in (0,1) for j in range(4))
        occupied+=bool(v);terms.append(str(v*weight))
        if it%32==0:print('fixture',it,occupied,flush=True)
    tot=sum(map(Q,terms))/8
    f=W/'B9-weighted-contact.json'
    f.write_text(json.dumps(dict(word=target,weight_sum=str(tot),normal=N,normal_square=str(inner(N,N)),hard=hard,hard_determinant=de,
       rho_ratios=controls,per_fixture=terms,active=occupied,prime=65537,residue=(tot.numerator*pow(tot.denominator,-1,65537))%65537,
       inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),PACK,SEP,D2,GATE,W/'B9_plane_contact.py')}),
       separators=(',',':'))+'\n')
    print('total',str(tot)[:90],'nonzero',bool(tot),sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
