"""Further exact character checks: torsion target and memo's jet sectors."""
import b5_character_audit as w
import numpy as np,json,time
from collections import Counter
from math import comb
start=time.time();root=w.root
one=w.fromdict({w.zero:1});V=w.fromdict(Counter(w.vec));S=w.fromdict(Counter(w.spin))
E={n:w.fromdict(d) for n,d in w.wedge.items()};ss=w.symmetric(w.spin,4);fs=w.symmetric(w.F,2)
sv2=w.symmetric(w.vec,2)[2];traceless=w.add((1,sv2),(-1,one))
rho=w.multiply(w.add((1,E[2]),(-1,V)),S)
W=w.add((1,w.symmetric(w.wedge[2],2)[2]),(-1,E[4]),(-1,sv2))
DF=w.add((1,w.multiply(V,w.fromdict(w.F))),(-1,w.fromdict(w.exterior(w.vec,5))),(-1,E[3]))
assert W.dim()==1144 and DF.dim()==3003
def exterior_char(ch,nmax):
    d=ch.sparse();mn=np.min(list(d),axis=0);mx=np.max(list(d),axis=0);es=[one]
    for n in range(1,nmax+1):
        ar=np.zeros(tuple((n*(mx-mn))//2+1),dtype=np.int64);lo=n*mn
        for k in range(1,n+1):
            prev=es[n-k]
            for v,c in d.items():
                st=(prev.lo+k*np.array(v)-lo)//2
                ar[tuple(slice(int(s),int(s+sz)) for s,sz in zip(st,prev.ar.shape))]+=(-1)**(k+1)*c*prev.ar
        assert np.all(ar%n==0);ar//=n
        assert np.all(ar>=0) and int(ar.sum())==comb(ch.dim(),n)
        es.append(w.Char(ar,lo))
    return es
er=exterior_char(rho,3)
def mult(n,ch):
    split=[w.multiplicity(ch,[n,n]+[n-2*a]*3) for a in range(n//2+1)]
    return {'dimension':sum(split),'split':split}
spaces={'z_general':mult(6,w.multiply(w.multiply(V,fs[1]),er[2])),
    'k16_F2W':mult(6,w.multiply(w.multiply(V,fs[2]),W)),
    'k16_F2DF':mult(6,w.multiply(w.multiply(V,fs[2]),DF)),
    'k07_F2rho':mult(7,w.multiply(fs[2],rho)),
    'k07_Wrho':mult(7,w.multiply(W,rho)),
    'k07_DFrho':mult(7,w.multiply(DF,rho)),
    'unwanted_rho3':mult(7,w.multiply(V,er[3])),
    'unwanted_FW_rho':mult(7,w.multiply(w.multiply(w.multiply(V,fs[1]),W),rho)),
    'unwanted_FDF_rho':mult(7,w.multiply(w.multiply(w.multiply(V,fs[1]),DF),rho))}
for k,v in spaces.items():print(k,v,flush=True)
H16=w.add((1,w.multiply(V,ss[2])),(-1,w.multiply(S,S)),(-1,traceless))
hd=w.decompose(H16);assert H16.dim()==4719
assert hd=={(4,2,0,0,0):1,(4,2,2,2,2):1}
H17=w.add((1,w.multiply(V,ss[3])),(-1,w.multiply(S,ss[2])),(-1,w.multiply(traceless,S)),(1,w.multiply(V,S)))
dec17=w.decompose(H17)
mfields=w.multiply(fs[2],rho)
m15=sum(c*w.multiplicity(mfields,h) for h,c in dec17.items())
old=json.loads((root/'b5_character_audit.json').read_text())
from ast import literal_eval
dec18={literal_eval(k):v for k,v in old['H1_irreps'].items()}
zcy=sum(c*w.multiplicity(w.multiply(fs[1],er[2]),h) for h,c in dec18.items())
report={'scope':__doc__,'spaces':spaces,'H1_total_degree_6':{str(h):w.dim_irrep(h) for h in hd},
        'H1_total_degree_6_dimension':H16.dim(),'cycle_m15_F2rho_dimension':m15,
        'cycle_z_Frho2_dimension':zcy,'seconds':time.time()-start}
(root/'b5_extension_dimensions.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print('TORSION',report['H1_total_degree_6'],'m15',m15,'cycle z',zcy,'seconds',time.time()-start,flush=True)
