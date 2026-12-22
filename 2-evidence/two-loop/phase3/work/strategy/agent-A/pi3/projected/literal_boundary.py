"""Literal eight-state E(5,10) CE read in five dimensions, using Bareiss determinants.
This code evaluates the word without the pivot reduction or four-dimensional trace formula.
"""
from itertools import combinations, permutations
from functools import lru_cache
from math import prod
from pathlib import Path
import json,sys,time
import numpy as np
import absolute_boundary as ab
P=ab.P
word=((0,3,6),(2,3,5,6),(1,3,6,7))
perms=np.array(list(permutations(range(8))),dtype=np.int16)
def det5(rows):
    m=[list(map(int,r)) for r in rows];sg=1;prev=1
    for i in range(4):
        j=next((j for j in range(i,5) if m[j][i]),None)
        if j is None:return 0
        if j!=i:m[i],m[j]=m[j],m[i];sg=-sg
        v=m[i][i]
        for j in range(i+1,5):
            for k in range(i+1,5):m[j][k]=(m[j][k]*v-m[j][i]*m[i][k])//prev
        prev=v
    return sg*m[4][4]
def ordered_table(k,arity,heads):
    t=np.zeros((8,)*arity,dtype=np.int64)
    for ids in combinations(range(8),arity):
        v=det5(heads+[k[i] for i in ids])%P
        for pp in permutations(range(arity)):
            sign=(-1)**sum(pp[i]>pp[j] for i in range(arity) for j in range(i+1,arity))
            t[tuple(ids[j] for j in pp)]=sign*v
    return t
def nine(k,a,spec=word,formk=None):
    if formk is None:formk=k
    extended=len(spec)==4
    tot=0
    for i in range(9):
        ix=[j for j in range(9) if i!=j];kk=k[ix];aa=a[ix];fk=formk[ix]
        pairs=np.zeros((8,8),dtype=np.int64)
        for l,r in combinations(range(8),2):
            pairs[l,r]=pairs[r,l]=det5([k[i],fk[l],aa[l],fk[r],aa[r]])%P
        terms=np.ones(len(perms),dtype=np.int64)
        for l in range(0,6 if extended else 8,2):terms=terms*pairs[perms[:,l],perms[:,l+1]]%P
        if not terms.any():continue
        if extended:
            for base,subset in zip((6,7),spec[:2]):
                singles=np.zeros((8,8,8),dtype=np.int64)
                for x in range(8):
                    for y,z in combinations(range(8),2):
                        value=det5([k[i],fk[x],aa[x],kk[y],kk[z]])%P
                        singles[x,y,z]=value;singles[x,z,y]=-value
                terms=terms*singles[perms[:,base],perms[:,subset[0]],perms[:,subset[1]]]%P
        t3=ordered_table(kk,3,[k[i],a[i]])
        t4=ordered_table(kk,4,[k[i]])
        for subset,t in zip(spec[2:] if extended else spec, [t3,t4] if extended else [t3,t4,t4]):terms=terms*t[tuple(perms[:,j] for j in subset)]%P
        tot+=int(terms.sum())
    return tot%P
def trace(h,a,spec=word):
    h0=np.column_stack([h,np.zeros(8,dtype=int)])
    potentials=np.column_stack([a,np.zeros(8,dtype=int)])
    pplus=np.array([0,0,0,0,1]);pminus=-h0.sum(axis=0)-pplus
    charged=[pplus,pminus];reads=[]
    for rev in (False,True):
        answer=0
        for axis in range(4):
            e=np.eye(5,dtype=int)[axis];x=e.copy()
            if rev:x[-1]=-h[:,axis].sum()
            kv=charged[int(rev)];kf=charged[1-int(rev)]
            assert x@kv==0
            ks=np.vstack([h0,kf]);aa=np.vstack([potentials,e])
            for j in range(9):
                K=ks.copy();A=aa.copy()
                K[j]+=kv;A[j]=(x@ks[j])*aa[j]-(x@aa[j])*ks[j]
                if A[j].any():answer+=nine(K,A,spec)
        reads.append(answer%P)
    return reads,(reads[0]-reads[1])*pow(8,-1,P)%P
def main():
    _,h,a,_,_=ab.load()
    doc=json.loads((ab.HERE/("absolute-"+str(P)+".json")).read_text())
    rows=[int(x) for x in sys.argv[2:]] or [0,1,131]
    control=[]
    for row in rows:
        orientations,result=trace(h,a[row])
        assert result==doc["columns"][0][row],(row,result,doc["columns"][0][row])
        control.append(dict(row=row,orientations=orientations,signed=result,wrong_unsigned=(sum(orientations)*pow(8,-1,P))%P))
    print(P,control,flush=True)
    (ab.HERE/("literal-"+str(P)+".json")).write_text(json.dumps(control,indent=2)+"\n",encoding="ascii")
if __name__=="__main__":main()
