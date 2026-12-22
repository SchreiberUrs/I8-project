"""Independent rational highest-line couplings, five-plane ambient count, and raw positive ceilings."""
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import json
from B11_contacts import W,CHI,SOURCE,digest
from B11_fibre import DB,seed,word_vectors,pattern,act,mod
from B11_hook_exact import append_basis,spin_dual,qt
def dbasis(kind,pair):
    s=seed(kind,pair)
    b=DB[kind]
    return word_vectors(s,b['words']),[[Q(t) for t in row] for row in b['inverse']]
def newbasis(initial,dim):
    words=[];basis=[];queue=[((),initial)];piv={}
    for w,v in queue:
        if not append_basis(piv,v):continue
        words.append(w);basis.append(v)
        for f in range(6):queue.append((w+(f,),act(f,v)))
    assert len(basis)==dim
    dual=list(map(spin_dual,basis))
    G=qt([[sum(c*b.get(m,0) for m,c in a.items()) for b in dual] for a in basis])
    assert G==G.transpose()
    for i in range(6):
        B=qt([[sum(c*b.get(m,0) for m,c in act(i,a).items()) for b in dual] for a in basis])
        assert all(not c for c in (B+B.transpose()).entries())
    A=G.inv()
    return basis,[[Q(str(A[i,j])) for j in range(dim)] for i in range(dim)]
def theta(V,H,m,U=None):
    if U is None:U=V
    L,R,T=pattern(m)
    ans=Q(0)
    for l,r,c in zip(L,R,T):
        left=[(i,v[int(l)]) for i,v in enumerate(V) if int(l) in v]
        right=[(i,v[int(r)]) for i,v in enumerate(U) if int(r) in v]
        ans+=Q(int(c),64)*sum(x*y*H[i][j] for i,x in left for j,y in right)
    return ans
def main():
    leading=SOURCE/'seven-gram-leading-exact.json';even=SOURCE/'seven-gram-even-fourier.json';jets=SOURCE/'seven-gram-obstruction-types.json'
    rg=json.loads(leading.read_bytes());par=json.loads(even.read_bytes());jj=json.loads(jets.read_bytes())
    degrees={(v['angular'],v['exterior']):v['dimension'] for v in rg['angular']}
    dims={h:sum(v for (a,d),v in degrees.items() if a==h and d<12)+sum(x['even_bound']*x['sections'] for x in par if x['angular']==h) for h in (2,4,6)}
    positive=[sum(e['bound'] for e in jj[str(i)]['entries']) for i in (1,2,3)]
    assert dims=={2:2231,4:384,6:19} and positive==[4,3,0]
    a,ai=dbasis('alternating',(0,1));b,bi=dbasis('symmetric',(0,0));u,_=dbasis('symmetric',(1,1));t,_=dbasis('symmetric',(0,1));s,si=dbasis('scalar',())
    hooks,hi=newbasis({23:1},10);square,qi=newbasis({15:1},5)
    old=SOURCE/'seven-gram-chiral-recoupling.json';r=json.loads(old.read_bytes())
    m8,m12=r['label22']['eight_mask'],r['label22']['twelve_mask']
    C=[[theta(a,ai,m),theta(b,bi,m,u)+theta(u,bi,m,b)-2*theta(t,bi,m)] for m in (m8,m12)]
    minor=Q(str(qt(C).det()));assert C==[[Q(13,32),Q(-9,80)],[Q(1,4),Q(-3,10)]] and minor==Q(-3,32)
    flags={'scalar_angular_six':(s,si,3355443),'sym_400_angular_four':(b,bi,r['symmetric']['mask']),
        'hook_422_angular_two_eight':(hooks,hi,831),'hook_422_angular_two_twelve':(hooks,hi,197631),
        'square_440_angular_two_twelve':(square,qi,3146751)}
    resc={k:theta(v,h,m) for k,(v,h,m) in flags.items()}
    assert all(resc.values())
    assert [mod(i,1009) for i in resc.values()]==[347,631,253,505,253]
    dst=W/'B11-geometry.json';inputs=[Path(__file__),W/'B11_fibre.py',W/'B11_hook_exact.py',leading,even,jets,old,CHI/'work/angular-couplings/chiral-bases.json']
    dst.write_text(json.dumps(dict(leading_by_angle=dims,leading_high=403,leading_two=2231,positive_raw_by_jet=positive,
        high_220_matrix=[[str(x) for x in row] for row in C],high_220_minor=str(minor),
        physical_cartan_reads={k:dict(mask=flags[k][2],rational_value=str(q)) for k,q in resc.items()},
        hook_and_square_gram_generator_identities=12,inputs={f.name:digest(f) for f in inputs}),indent=2)+'\n',encoding='utf-8')
    print(dims,positive,resc,digest(dst),flush=True)
if __name__=='__main__':main()

