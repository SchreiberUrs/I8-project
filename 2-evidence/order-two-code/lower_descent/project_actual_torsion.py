"""Fix the 429+4290 algebraic torsion representative of an actual R14.

Projects in the diagonal Clifford frame, translates back, and checks
J(t_projected)+tau(g22)=-R14 exactly. No physical coefficient is claimed.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import reduce
from math import lcm,gcd
from itertools import combinations,combinations_with_replacement
import json,time,sys
import numpy as np
import actual_cubic_first_lift as a
from solve_actual_torsion_source import torsion_column
from certify_spencer_geometry import membrane_polynomial
from affine_source_solver import solve
from fourform_koszul_homotopies import tau_column
from dimension_half_geometric_factorization import weight
import spencer_general as g
root=a.root;e=a.e

OPS=[]
for i,j in e.pairs:
    X=e.gm((i,j));perm=np.argmax(abs(X),axis=0);sgn=X[perm,np.arange(32)]
    OPS.append((i,j,perm,sgn,int(e.eta[i]*e.eta[j])))

def twice(B,op,total):
    i,j,perm,sgn,_=op
    out=-(sgn[None,:,None]*B[:,perm,:]+B[:,:,perm]*sgn[None,None,:])
    if total:
        out[i]+=2*int(e.eta[j])*B[j]
        out[j]-=2*int(e.eta[i])*B[i]
    return out

def C4(B,total):
    out=np.zeros_like(B)
    for op in OPS:out-=op[4]*twice(twice(B,op,total),op,total)
    return out

def factors(B,roots,total):
    for r in roots:B=C4(B,total)-4*r*B
    return B

def to_null(B):
    out=np.zeros((11,32,32),dtype=object)
    for v in range(11):
        for b in range(11):
            if a.P[v,b]:out[v]+=int(a.P[v,b]*e.eta[b])*B[b]
    ans={}
    for v in range(11):
        for i in range(32):
            for j in range(i,32):
                x=out[v,i,j]*(1 if i==j else 2)
                if x:ans[v,(i,j)]=x
    return ans

def main():
    path=root/sys.argv[1] if len(sys.argv)>1 else root/'actual_bosonic_torsion_source_83001_mixed_solution.json'
    start=time.time();data=json.loads(path.read_text());source=json.loads((root/data['input']).read_text())
    Bn=np.zeros((11,32,32),dtype=object)
    for v,(i,j),co in data['torsion']:
        val=F(co)/(1 if i==j else 2);Bn[v,i,j]+=val
        if i!=j:Bn[v,j,i]+=val
    Pi2=a.P.T.copy();Pi2[10,10]=2
    B=np.zeros_like(Bn)
    for v in range(11):
        for b in range(11):
            if Pi2[v,b]:B[v]+=F(int(e.eta[v]*Pi2[v,b]),2)*Bn[b]
    den=lcm(*(F(v).denominator for v in B.flat));B=np.array([int(v*den) for v in B.flat],dtype=object).reshape(B.shape)
    n429=-factors(factors(B,[10,30],False),[10,24],True);d429=den*16*96*16*120
    n4290=factors(factors(B,[10,18],False),[28,30],True);d4290=den*16*240*16*168
    assert np.array_equal(C4(n429,False),72*n429) and np.array_equal(C4(n429,True),120*n429)
    assert np.array_equal(C4(n4290,False),120*n4290) and np.array_equal(C4(n4290,True),168*n4290)
    t429=to_null(np.array([F(v,d429) for v in n429.flat],dtype=object).reshape(B.shape))
    t4290=to_null(np.array([F(v,d4290) for v in n4290.flat],dtype=object).reshape(B.shape))
    projected=defaultdict(F,t429)
    for key,v in t4290.items():projected[key]+=v
    projected=a.clean(projected);M=membrane_polynomial()
    residual={((v,),tuple(mon)):-F(co) for v,mon,co in source['R14']}
    for (v,mon),co in projected.items():
        for key,x in torsion_column(v,mon,M).items():residual[key]=residual.get(key,F(0))-co*x
    residual=a.clean(residual);groups=defaultdict(dict)
    for (th,ss),co in residual.items():groups[tuple(g.VW[th[0]][k]+weight(ss)[k] for k in range(5))][th,ss]=co
    cols={w:[] for w in groups};labels={w:[] for w in groups}
    for th in combinations(range(11),2):
        for ss in combinations_with_replacement(range(32),2):
            sw=weight(ss);w=tuple(g.VW[th[0]][k]+g.VW[th[1]][k]+sw[k] for k in range(5))
            if w in cols:cols[w].append(tau_column((th,ss)));labels[w].append((th,ss))
    newg=[]
    for w,S in groups.items():
        sol=solve(cols[w],S);assert sol['in_image'],('Projected torsion no longer solves source',w)
        for j,co in sol['coordinates'].items():th,ss=labels[w][j];newg.append([list(th),list(ss),str(co)])
    report={'status':'PASS_ACTUAL_IRREDUCIBLE_TORSION_RECONSTRUCTION','input':path.name,'sector':source['sector'],
      '429_nonzero':bool(t429),'4290_nonzero':bool(t4290),'429_terms':len(t429),'4290_terms':len(t4290),
      'Casimir_eigenvalues_checked_exactly':True,'projected_torsion_plus_flux_solves_original_source':True,
      'torsion429':[[v,list(mon),str(co)] for (v,mon),co in sorted(t429.items())],
      'torsion4290':[[v,list(mon),str(co)] for (v,mon),co in sorted(t4290.items())],
      'g22':newg,'seconds':time.time()-start,
      'limits':'Chosen cstar and canonical first-lift representative; specialized admissible jets; the stated algebraic conventional projection only. Does not prove absence of additional derivative field redefinitions, full deformation consistency, or a physical Einstein coefficient.'}
    output=(root/'actual_irreducible_torsion_83001.json') if path.name=='actual_bosonic_torsion_source_83001_mixed_solution.json' else path.with_name(path.stem+'_irreducible.json')
    output.write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items() if k not in ['torsion429','torsion4290','g22']},flush=True)

if __name__=='__main__':main()
