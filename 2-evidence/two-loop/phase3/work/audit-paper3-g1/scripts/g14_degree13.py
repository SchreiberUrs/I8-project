"""G1.4: degree count for an invariant degree-13 parent (paper 3, Prop. Route G).
Generators: G4 (deg 4), Pontryagin p_k (deg 4k).  Optional extensions tested: the on-shell dual
seven-form G7 (deg 7, closed only modulo G4^2), the Euler form of an auxiliary 12-bundle (deg 12)."""
import json
def monomials(gens,deg):
    out=[]
    def rec(i,left,cur):
        if left==0: out.append(dict(cur)); return
        if i==len(gens): return
        name,d=gens[i]
        k=0
        while k*d<=left:
            if k: cur[name]=k
            rec(i+1,left-k*d,cur)
            k+=1
        cur.pop(name,None)
    rec(0,deg,{})
    return out
res={}
base=[('G4',4),('p1',4),('p2',8),('p3',12)]
res['deg12_basic']=monomials(base,12)
res['deg13_basic']=monomials(base,13)
res['deg13_with_G7']=monomials(base+[('G7',7)],13)
res['deg13_with_G7_and_e12']=monomials(base+[('G7',7),('e12',12)],13)
res['deg13_any_generators_deg_0mod4_plus_7']=[ (a,b) for a in range(4) for b in range(2) if 4*a+7*b==13]
print(json.dumps(res,indent=1)); json.dump(res,open('out/g14_degree13.json','w'),indent=1)
assert res['deg13_basic']==[] and res['deg13_with_G7']==[] and len(res['deg12_basic'])==7
