"""Independent matrix contraction controls for the six-field Ward result."""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
from math import gcd
from pathlib import Path
import json
import ward6 as w

def mm(a,b): return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def mat(ws):
    def f(p,e):
        pl=[sum(p[k]*w.G[k][j] for k in range(w.D)) for j in range(w.D)]
        el=[sum(e[k]*w.G[k][j] for k in range(w.D)) for j in range(w.D)]
        return [[p[i]*el[j]-e[i]*pl[j] for j in range(w.D)] for i in range(w.D)]
    fs=[f(p,e) for p,e in ws]
    @lru_cache(None)
    def power(mask):
        if not mask: return [[int(i==j) for j in range(w.D)] for i in range(w.D)]
        pieces=[mm(power(mask^(1<<i)),fs[i]) for i in range(len(ws)) if mask>>i&1]
        return [[sum(p[i][j] for p in pieces) for j in range(w.D)] for i in range(w.D)]
    @lru_cache(None)
    def tr(ids):
        a=power(sum(1<<i for i in ids)); return sum(a[i][i] for i in range(w.D))
    def mon(parts,ids=None):
        if ids is None: ids=tuple(range(len(ws)))
        if not parts:return int(not ids)
        return sum(tr(c)*mon(parts[1:],tuple(i for i in ids if i not in c)) for c in combinations(ids,parts[0]))
    return mon

def det3(a):
    return sum(a[0][j]*(a[1][(j+1)%3]*a[2][(j+2)%3]-a[1][(j+2)%3]*a[2][(j+1)%3]) for j in range(3))

def main():
    root=Path(__file__).resolve().parents[1]
    raw=json.loads((root/'results/ward6.json').read_text()); coef=[Q(raw['rref'][i][-1]) for i in range(3)]
    primitive=[]
    for rec in raw['data']:
        ws=w.waves(rec['seed'],rec['kind']); fun=mat(ws)
        cs=[fun(p) for p in [(6,),(4,2),(2,2,2)]]
        assert cs==list(map(Q,rec['contact']))
        vals=list(map(Q,rec['contact']))+[-Q(rec['exchange'])]
        assert all(x.denominator==1 for x in vals)
        g=0
        for x in vals:g=gcd(g,int(x))
        primitive.append([int(x)//g for x in vals])
    selected=[primitive[i] for i in (0,1,3)]
    determinant=det3([r[:3] for r in selected]); assert determinant
    extra=[]
    for seed,kind in [(3,'mhv'),(4,'scalar4'),(7,'plus')]:
        ws=w.waves(seed,kind); c=w.Vertex(ws).six(); e,_=w.exchange(ws)
        assert sum(a*b for a,b in zip(c,coef))+e==0
        extra.append([seed,kind,'0'])
    ws=w.waves(0,'scalar4'); e,_=w.exchange(ws); c=w.Vertex(ws).six()
    # Relabel and gauge-shift a photon; neither should change the amplitude pieces.
    for changed in [ws[::-1], ws[:4]+[(ws[4][0],w.add(ws[4][1],ws[4][0]))]+ws[5:]]:
        assert w.Vertex(changed).six()==c
        assert w.exchange(changed)[0]==e
    # Independent off-shell quartic currents via explicit matrices.
    offchecks=0
    for ids in combinations(range(6),3):
        if 0 not in ids: continue
        p=w.neg(w.add(*(ws[i][0] for i in ids))); group=[ws[i] for i in ids]
        for j in range(w.D):
            ext=(p,tuple(int(i==j) for i in range(w.D)))
            fun=mat(group+[ext]); v=fun((4,))-Q(1,4)*fun((2,2))
            assert v==w.current(group,p)[j]; offchecks+=1
    wrong=sum(c[i]*(coef[i]+(1 if i==0 else 0)) for i in range(3))+e
    assert wrong!=0
    # K4 normalization with unit-denominator helicity representatives.
    ls=[(1,0),(0,1),(1,1),(1,2)]; ts=[(-3,-4),(-5,-7),(1,1),(2,3)]
    br=lambda a,b:a[0]*b[1]-a[1]*b[0]
    ps=[w.outer(l,t) for l,t in zip(ls,ts)]
    es=[tuple(Q(x,br(ts[i],(2,5))) for x in w.outer(ls[i],(2,5))) if i<2 else tuple(Q(x,br((1,7),ls[i])) for x in w.outer((1,7),ts[i])) for i in range(4)]
    k4=w.Vertex(list(zip(ps,es))).quartic(); norm=k4/(br(ls[0],ls[1])**2*br(ts[2],ts[3])**2)
    assert norm==16
    out={'primitive_rows':primitive,'selected_rows':selected,'selected_determinant':str(determinant),'independent_matrix_contact_checks':len(raw['data'])*3,'independent_offshell_current_checks':offchecks,'extra_frames':extra,'permutation_and_gauge_checks':'passed','wrong_order2_x_plus_one_residual':str(wrong),'K4_MHV_normalization':str(norm)}
    (root/'results/controls.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__': main()

