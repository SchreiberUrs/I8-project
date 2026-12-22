"""Independent integer and rational replay for the seven-field-strength witness.

No modular geometry, reduced-wave cache or random choices are used. First
sum all differential placements on the seven specified neutral forms.
Then use the literal rational signed currents in the complete upper packet.
"""
import ast
import gzip
import hashlib
import json
from itertools import combinations, permutations
from pathlib import Path
from time import perf_counter
from fractions import Fraction
import physical_gravitino_cut
import numpy as np
from A0012_onepoint_upper import chart, vp
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
ORD=list(permutations(range(4)))
SIG={v:(-1)**sum(v[i]>v[j] for i in range(4) for j in range(i+1,4)) for v in ORD}


def det4(v):
    return sum(s*int(v[0,a])*int(v[1,b])*int(v[2,c])*int(v[3,d]) for (a,b,c,d),s in SIG.items())


def geometry(points, fixtures, ids):
    n=len(ids)
    F=np.zeros((n,8,4,4),dtype=np.int64)
    A=np.array([fixtures[j][2] for j in ids],dtype=np.int64)
    for (a,b,c,d),s in SIG.items():
        F[:,:,c,d]+=s*points[None,:,a]*A[:,:,b]
    hF=np.einsum('fima,ja->fijm',F,points)
    scalar=np.einsum('fijm,km->fikj',hF,points)
    # scalar[f,i,k,j] = F_i(h_k,h_j).
    volume=np.zeros((n,8,8),dtype=np.int64)
    for a,b,c,d in ORD:
        volume+=SIG[a,b,c,d]*F[:,:,a,b,None]*F[:,None,:,c,d]
    dmax=max(abs(det4(points[list(t)])) for t in combinations(range(8),4))
    limit=(5040*dmax*int(np.abs(volume).max())*int(np.abs(scalar).max())**3*
           int(np.abs(hF).max())**2)
    assert limit < 2**63
    ret=np.zeros((n,8,8,4,4),dtype=np.int64)
    nonzero_dets=0
    for m in range(8):
        controls()
        for J in permutations(j for j in range(8) if j!=m):
            j0,j1,j2,j3,j4,j5,j6=J
            det=det4(points[[j0,j1,j2,j3]])
            if not det:continue
            nonzero_dets+=1
            v=(det*volume[:,j0,j1]*scalar[:,j4,j3,j6]*
               scalar[:,j5,j0,j2]*scalar[:,j6,j4,j3])
            ret[:,m,j4]+=np.einsum('f,fa,fb->fab',v,hF[:,j2,j5,:],hF[:,j3,j6,:])
    return ret,limit,nonzero_dets


def residue(q,p):
    return q.numerator%p*pow(q.denominator,-1,p)%p


def main():
    t=perf_counter()
    h=np.array(chart()[0],dtype=np.int64)
    f,w=vp.load_public()
    ids=[i for i,v in enumerate(w) if v]
    index={j:i for i,j in enumerate(ids)}
    contacts=json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged']
    neutral,limit,ndet=geometry(h[:8,:4],f,ids)
    t1=perf_counter()
    weights=[Fraction(0) for _ in range(8)]
    test=[]
    total_terms=0
    with gzip.open(ROOT/'A0012-upper-payload-231.jsonl.gz','rt',encoding='ascii') as stream:
        for line in stream:
            j,o,a,coeff,bos,sp=json.loads(line)
            if j%17==0:controls()
            ps=h[9-o]
            pw=int(ps[4])
            q=contacts[4*o+a]
            hp=[Fraction(0) for _ in range(5)]
            for k,v in q['physical']['H']:
                u,c=ast.literal_eval(k)
                assert c==10 and 5<=u<10
                hp[u-5]=Fraction(v)
            x=[sum(int(h[l,u])*hp[u] for u in range(4)) for l in range(8)]
            for mask,(tag,mult,wave) in bos:
                if tag!='H' or mask.bit_count()!=1:continue
                m=mask.bit_length()-1
                g=[[0]*5 for _ in range(5)]
                for k,v in wave:
                    a0,b0=divmod(k,11)
                    if a0<5 and b0<5:g[a0][b0]=g[b0][a0]=v
                mat=[[int(g[u][v]-pw*int(ps[u])*g[4][v]-pw*int(ps[v])*g[u][4]+
                          int(ps[u])*int(ps[v])*g[4][4]) for v in range(4)] for u in range(4)]
                if not any(map(any,mat)):continue
                ten=neutral[index[j],m]
                z=Fraction(0)
                for l in range(8):
                    if not x[l]:continue
                    d=sum(mat[u][v]*int(ten[l,u,v]) for u in range(4) for v in range(4))
                    z+=x[l]*d
                weights[m]+=Fraction(coeff)*Fraction(mult)*pw**7*z
                total_terms+=1
    value=12*sum(weights)
    assert value and residue(value,1009)==507
    digits=str(value)
    for p in (1009,65537,1000003):
        test.append([p,residue(value,p),[residue(v,p) for v in weights]])
    print(json.dumps(dict(exact_value=digits,value_text_sha256=hashlib.sha256(digits.encode('ascii')).hexdigest(),
        exact_potential_by_neutral=list(map(str,weights)),independent_prime_checks=test,
        exact_integer_accumulator_bound=limit,nonzero_determinant_permutations=ndet,
        actual_nonzero_metric_placements=total_terms,
        fixed_recipe='x=4; volume momenta 0,1,2,3,Hs; two metric leaves in C2,C3 with h5,h6; C4(h3,h6), C5(h0,h2), C6(h4,h3)',
        geometry_seconds=t1-t,seconds=perf_counter()-t),indent=2))

if __name__=='__main__':main()
