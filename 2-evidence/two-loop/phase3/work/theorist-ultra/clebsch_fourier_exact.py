"""A practical exact finite Fourier detector, with an independent 3+5 source convolution on every reading."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import json,sys
from math import lcm,gcd
from time import monotonic
from fractions import Fraction as Q
from itertools import product,combinations
from functools import lru_cache
from hashlib import sha256
import numpy as np
from clebsch_fourier_margin import Factors,margin,evaluate,frames,tables
from clebsch_exact_detector import input_columns,flint_types
from clebsch_upper_projection import gz,pivots,hc
from neutral_sewn_factor import graphs as source_graphs
DATA="clebsch-fourier-214-integers.npz";OUT="clebsch-fourier-214-detector.json"
@lru_cache(None)
def srcprep(mm,nn):
    m=np.array(mm);n=np.array(nn);nf=len(m);ng=len(n);M=nf*ng
    def words(k):
        w=np.array(list(product(range(M),repeat=k)),dtype=np.int16)
        cnt=np.column_stack(([(w//ng==i).sum(axis=1) for i in range(nf)]+[(w%ng==j).sum(axis=1) for j in range(ng)]))
        keep=np.flatnonzero((cnt<=np.r_[m,n][None,:]).all(axis=1));return w[keep],cnt[keep]
    w3,c3=words(3);w5,c5=words(5)
    margin_list,i3=np.unique(c3,axis=0,return_inverse=True);id3={tuple(x):j for j,x in enumerate(margin_list)}
    i5=np.array([id3[tuple(v)] for v in np.r_[m,n]-c5]);return w3,i3,w5,i5
@lru_cache(None)
def sg():return source_graphs()
def independent_source(m,n,fc,vals):
    w3,i3,w5,i5=srcprep(m,n);t=np.sign(fc.t)*np.r_[0,vals][abs(fc.t)]
    d=np.sign(fc.d)*np.r_[0,vals][abs(fc.d)];x,y,z=w3.T
    c=np.zeros((int(i3.max())+1,len(fc.mode)),np.int64)
    np.add.at(c,(i3,z),t[x,y,z]*t[y,x,z])
    gg,weight=sg();right=np.zeros(len(w5),np.int64)
    for g,w in zip(gg,weight):
        if not w:continue
        v=np.ones(len(w5),np.int64)
        for j in range(4):v*=t[w5[:,j],w5[:,g[4+2*j]-3],w5[:,g[5+2*j]-3]]
        right+=w*v
    left=(c@d)[i5,w5[:,-1]]
    # Integer bounds for the contracted blocks, followed by an unbounded exact final scalar.
    h=int(abs(t).max());ss=sum(map(abs,weight))
    assert max(ss*h**4, len(w3)*h*h*int(abs(d).max()))<2**63
    ix=np.flatnonzero((left!=0)&(right!=0))
    return sum(int(left[j])*int(right[j]) for j in ix)
def build_jobs(choice):
    labels=choice["labels"];fp=frames(246,3,3);fc=Factors(3,3)
    A=np.zeros((len(labels),787),np.int64);y=[0]*len(labels)
    reference=np.load(hc.HERE/'clebsch-separating-fourier-margins.npz')['local']
    for i,ms in enumerate(choice["margins"]):
        todo=[(j,k) for j,(g,k) in enumerate(labels) if g==i]
        if not todo:continue
        m,n=map(tuple,ms);ids=[k for j,k in todo];rows=[j for j,k in todo]
        vals=fc.values([fp[k] for k in ids]);ks,coeff=margin(m,n,fc)
        A[rows]=evaluate(ks,coeff,vals);assert np.array_equal(A[rows]%1009,reference[i,ids])
        for j,v,k in zip(rows,vals,ids):
            assert np.any(np.array(m+n)@np.array(fp[k]))
            y[j]=independent_source(m,n,fc,v)
        print("exact Fourier margin",m,n,len(rows),"signed source nonzero",sum(bool(y[j]) for j in rows),flush=True)
    return A,np.array(y,np.int64)
def expand_rule(out):
    V=frames(246,3,3);ids=sorted(set(j for g,j in out['support']))
    out['frames']={str(j):V[j] for j in ids}
    out['occupation_tables']={str(g):tables(tuple(out['margins'][g][0]),tuple(out['margins'][g][1]))
                              for g in sorted(set(g for g,j in out['support']))}
    target=tuple(-x for x in hc.geom()[9][:4]);directions=[]
    for g,j in out['support']:
        H=tuple(map(int,np.array(sum(out['margins'][g],[]))@np.array(V[j])))
        d=tuple(a-b for a,b in zip(target,H))
        i,k=next((i,k) for i,k in combinations(range(4),2) if H[i]*d[k]!=H[k]*d[i])
        det=H[i]*d[k]-H[k]*d[i];s=[Q(0)]*4;s[i]=Q(d[k],det);s[k]=-Q(d[i],det)
        assert sum(x*y for x,y in zip(s,H))==1 and sum(x*y for x,y in zip(s,d))==0
        directions.append(dict(total=H,delta=d,ell=list(map(str,s))))
    out['center_maps']=directions
    out['center_map_convention']='In support order, apply x -> x + delta * ell(x) to each scalar momentum before building the nine neutral modes. Each map has determinant one and sends total to (4,2,2,3).'
    out['product_weight']='For each listed occupation table t, use the ensemble numerator divided by the common denominator and by the product of the nine factorials t_ir!.'
    return out
def system(A,pos):
    J,ds=input_columns();G=np.array(gz("local-data")['binary'],dtype=object)
    L=np.array([[int(t) for t in row['coeff']] for row in gz("morning-affine-tests")['rows']],dtype=object)
    U=[[Q(v) for v in row] for row in hc.archive(hc.DUAL,"d2-section-columns.json")["primitive_constraint_columns"]]
    a=A.astype(object)@J;v=(L@G)@J
    assert np.array_equal(80*a[:,-1],ds[-1]*pos.astype(object))
    # Unknowns are the new weights and an auxiliary old 42-row relative-annihilating covector.
    T=np.vstack((a[:,:-1],-v[:,:-1]))
    for j in range(11):
        k=364+j;den=lcm(ds[j],*(r[j].denominator for r in U));T[:,k]*=den//ds[j]
        for i,r in enumerate(U):T[len(A)+i,k]+=int(den*r[j])
    T=np.column_stack((T,np.r_[pos.astype(object),np.zeros(len(L),dtype=object)]))
    return T
def run(choice_name='clebsch-fourier-selected.json',data_name=DATA,out_name=OUT,builder=build_jobs,enrich=expand_rule):
    for path,pin in hc.PINS.items():assert sha256(path.read_bytes()).hexdigest()==pin
    choice=json.loads((hc.HERE/choice_name).read_text());st=monotonic();save='--save' in sys.argv
    if '--replay-jets' in sys.argv or not (hc.HERE/data_name).is_file():
        A,pos=builder(choice)
        if save:np.savez_compressed(hc.HERE/data_name,binary=A,source80=pos)
    else:
        z=np.load(hc.HERE/data_name);A,pos=z['binary'],z['source80']
    T=system(A,pos);p=1009
    if '--verify' in sys.argv:
        out=json.loads((hc.HERE/out_name).read_text());de=int(out['denominator']);num=list(map(int,out['numerators']+out['auxiliary_numerators']))
    else:
        # Divide out row content only for the solve and undo it on the unknowns.
        scales=[gcd(*map(int,row)) or 1 for row in T];sm=T//np.array(scales,dtype=object)[:,None]
        mm=np.array(sm%p,np.int64);cols=pivots(mm,p)[0];rows=pivots(mm[:,cols].T,p)[0]
        assert len(cols)==len(rows) and 375 in cols
        Z,R=flint_types();M=Z(sm[np.ix_(rows,cols)].tolist())
        right=Z([[80 if j==375 else 0] for j in cols])
        print("exact solve dimension",len(rows),"largest entry digits",max(len(str(q)) for q in sm.flat),flush=True)
        xx=R(M.transpose()).solve(R(right),algorithm="dixon");a0,b0=xx.numer_denom()
        w=[Q(0)]*len(T)
        for j,k in enumerate(rows):w[k]=Q(int(a0[j,0]),int(b0)*scales[k])
        de=lcm(*(q.denominator for q in w));num=[int(q*de) for q in w]
    outrow=np.array(num,dtype=object)@T
    assert not np.any(outrow[:-1]) and outrow[-1]==80*de
    if save:
        out=dict(support=choice["labels"],margins=choice["margins"],numerators=list(map(str,num[:len(A)])),auxiliary_numerators=list(map(str,num[len(A):])),
                 denominator=str(de),classical_value="1",constituents=choice["constituents"],ordered_neutral_cost=choice["ordered_neutral_cost"],
                 integral_data_sha256=sha256((hc.HERE/data_name).read_bytes()).hexdigest())
        (hc.HERE/out_name).write_text(json.dumps(enrich(out),indent=2)+"\n",encoding="ascii")
    print("verified 364 relative local identities, 11 upper cancellations, 1 source: support",sum(bool(x) for x in num[:len(A)]),"denominator digits",len(str(de)),"seconds",round(monotonic()-st,2),flush=True)
if __name__=="__main__":run()

