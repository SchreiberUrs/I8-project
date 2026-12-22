"""Independent full integer determinant polarization by subset differences and exact FLINT determinants."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from hashlib import sha256
from math import lcm
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import json
import numpy as np
from B10_contact_exact import W,PACK,SEP,D2,A,neutral,as_dict,strength,normal_pair,inner_forms
from B8_nine_plane_d9 import fmpz_mat

def inputs(I):
    with ZipFile(PACK) as z:hard=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
    with ZipFile(SEP) as z:fx=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:weights=list(map(int,json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']))
    ch=json.loads((A/'A0012-onepoint-contact.json').read_bytes())['charged']
    rows=[(j,r) for j,w in enumerate(weights) if w for r in range(len(ch))]
    p=[tuple([22*b for b in h]+[(int(i==8)-int(i==9))*x for x in (-5,6,-5,6,0)]) for i,h in enumerate(hard)]
    n=[-1,-2,-3,-5,-1,0,0,0,0,1]
    scales=[1]*10;F=[];ev=[]
    for i in range(10):
        if i<8:
            pot=[neutral(hard[i],k) for k in range(4)]
            val=[[int(t) for t in fx[j][2][i]] for j,r in rows]
        else:
            raw=[z['charged_C'] if 8+z['orientation']==i else z['physical']['C'] for z in ch]
            scales[i]=lcm(*(Q(v).denominator for z in raw for k,v in z));pot=[as_dict(z,scales[i]) for z in raw]
            val=[[int(a==r) for a in range(8)] for j,r in rows]
        F.append([strength(p[i],v) for v in pot])
        ev.append(np.asarray(val,dtype=object))
    dbl=[[[normal_pair(f,n,p[a]) for f in fs] for fs in F] for a in I]
    def pair(i,j,a,b):
        v=np.asarray([[inner_forms(f,g) for g in dbl[b][j]] for f in dbl[a][i]],dtype=object)
        return ((ev[i]@v)*ev[j]).sum(axis=1)
    idx=list(combinations_with_replacement(range(5),2));labs=list(combinations_with_replacement(range(10),2))
    terms=np.empty((len(rows),len(labs),15),dtype=object)
    for l,(i,j) in enumerate(labs):
        for k,(a,b) in enumerate(idx):
            x=pair(i,j,a,b)
            if i!=j:x=x+pair(i,j,b,a)
            terms[:,l,k]=x
    wt=[Q(weights[j])*Q(ch[r]['trace_over_lift_volume']) for j,r in rows]
    cols=[idx.index(tuple(sorted((i,j)))) for i in range(5) for j in range(5)]
    return terms,wt,[(1<<i)|(1<<j) for i,j in labs],cols,scales[8]*scales[9]*22**20*(-2)**5

def main():
    prior=W/'B10-rank-five-contact.json';prefs=json.loads(prior.read_bytes());I=prefs['momentum_basis']
    vol=Q(prefs['five_volume_square_sum'])
    start=perf_counter();terms,w,loc,cols,den=inputs(I)
    dig=sha256();total=Q();nn=0;minors=0
    ps=[1009,1013,65537]
    refs=[prefs['results'][str(p)]['fixture_values'] for p in ps]
    masks=[(i,(-1)**(10-i.bit_count())) for i in range(1024) if i]
    for row,((raw),weight) in enumerate(zip(terms,w)):
        T=np.zeros((1024,15),dtype=object);T[loc]=raw
        for j in range(10):
            u=1<<j;v=T.reshape(-1,2*u,15);v[:,u:]+=v[:,:u]
        # Include all same-label squares. Forward differences remove them after determinants.
        vals=T[:,cols].tolist()
        d=sum(s*int(fmpz_mat(5,5,vals[k]).det()) for k,s in masks)
        x=vol*d/den
        for p,ref in zip(ps,refs):
            assert x.numerator*pow(x.denominator,-1,p)%p==ref[row],(row,p)
        dig.update((str(x)+'\n').encode())
        total+=weight*x;nn+=bool(x);minors+=1023
        if (row+1)%462==0:print('products',row+1,'seconds',round(perf_counter()-start,1),flush=True)
    for p in ps:assert total.numerator*pow(total.denominator,-1,p)%p==prefs['results'][str(p)]['raw']
    dst=W/'B10-rank-five-exact.json';src=(Path(__file__),prior,W/'B10_contact_exact.py',PACK,SEP,D2,A/'A0012-onepoint-contact.json')
    dst.write_text(json.dumps(dict(raw_upper=str(total),product_values_sha256=dig.hexdigest(),exactly_nonzero_products=nn,
      total_products=len(w),integer_determinants=minors,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('nonzero',nn,'denominator',total.denominator,'sha',sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

