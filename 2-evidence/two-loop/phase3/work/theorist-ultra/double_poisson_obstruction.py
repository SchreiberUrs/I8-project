"""Prove a rational column relation on the entire semisimple double-Poisson Clebsch locus."""
from double_poisson_slice import raw,exact,sample_rows,sites,np
from clebsch_fourier_exact import system,flint_types
from clebsch_exact_detector import input_columns
from clebsch_upper_projection import pivots,hc
from fractions import Fraction as Q
from math import gcd,lcm
from collections import Counter
from hashlib import sha256
from time import monotonic
import json,sys
OUT=hc.HERE/'double-poisson-obstruction.json'
def solve(n,save):
    A=[];st=monotonic()
    for i in range(0,n,12):
        z,k=exact(raw(sample_rows(min(12,n-i),i)));A.append(z)
    A=np.vstack(A);T=system(A[:,:-1],A[:,-1]);M=np.asarray(T%1009,np.int64)
    cols=pivots(M[:,:-1],1009)[0];rows=pivots(M[:,cols].T,1009)[0];Z,R=flint_types()
    v=R(Z(T[rows][:,cols].tolist())).solve(R(Z([[int(T[r,-1])] for r in rows])),algorithm='dixon')
    num,de=v.numer_denom();w=[int(num[j,0]) for j in range(len(cols))];de=int(de)
    assert all(sum(f*row[j] for j,f in zip(cols,w))==de*row[-1] for row in T)
    x=[0]*375
    for j,f in zip(cols,w):x[j]=f
    J,ds=input_columns();U=[[Q(v) for v in row] for row in hc.archive(hc.DUAL,'d2-section-columns.json')['primitive_constraint_columns']]
    for j in range(11):x[364+j]*=lcm(ds[j],*(row[j].denominator for row in U))//ds[j]
    rawco=list(map(int,J[:,:-1]@np.array(x,dtype=object)));g=gcd(de,*rawco)
    rawco=[v//g for v in rawco];src=de//g
    assert np.array_equal(A[:,:-1]@np.array(rawco,dtype=object),src*A[:,-1])
    z=dict(pinned={p.name:y for p,y in hc.PINS.items()},slice='mixed Hessian, F01=1, F03=F21=F23=0; indices grouped (0,2)|(1,3)',
           samples=n,compared_rows=len(T),columns=cols,coefficients=list(map(str,w)),denominator=str(de),
           raw_binary_coefficients=list(map(str,rawco)),source80_factor=str(src),verified_auxiliary_rows=42)
    if save:OUT.write_text(json.dumps(z,indent=2)+'\n',encoding='utf-8')
    print('rational double-Poisson relation rank',len(rows),'raw nonzeros',sum(map(bool,rawco)),'denominator digits',len(str(de)),'largest raw coefficient digits',max(len(str(v)) for v in rawco),'seconds',round(monotonic()-st,1),flush=True)
def verify(start=0,stop=None,save=False):
    r=json.loads(OUT.read_bytes());B=np.array(list(map(int,r['raw_binary_coefficients'])),dtype=object);y=int(r['source80_factor'])
    nodes=sites();stop=len(nodes) if stop is None else min(stop,len(nodes))
    st=monotonic();rules=Counter();hashes=sha256()
    for i in range(start,stop,16):
        a,k=exact(raw(nodes[i:min(i+16,stop)]));rules[k]+=len(a)
        assert np.array_equal(a[:,:-1]@B,a[:,-1]*y),('failed unisolvent site',i)
        for row in a:hashes.update((','.join(map(str,row))+'\n').encode('ascii'))
        if (i-start)//16%40==39:print('unisolvent',i+len(a),'of',stop,'seconds',round(monotonic()-st,1),'exact methods',dict(rules),flush=True)
    z=dict(start=start,stop=stop,rational_sites=stop-start,nodes=len(nodes),row_stream_sha256=hashes.hexdigest(),method_counts=dict(rules),
           relation_sha256=sha256(OUT.read_bytes()).hexdigest(),elapsed_seconds=round(monotonic()-st,1))
    assert not save or (start==0 and stop==len(nodes))
    if save:(hc.HERE/'double-poisson-unisolvent-certificate.json').write_text(json.dumps(z,indent=2)+'\n',encoding='utf-8')
    print(z,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='solve':solve(int(sys.argv[2]),'--save' in sys.argv)
    else:
        nums=[int(x) for x in sys.argv[2:] if x!='--save'];verify(*nums,save='--save' in sys.argv)

