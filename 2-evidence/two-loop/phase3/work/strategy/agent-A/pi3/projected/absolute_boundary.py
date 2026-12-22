"""Evaluate absolute nine-form CE boundaries on the centered, signed D9 tests.
Run python -B absolute_boundary.py [prime] [number_of_words]. Read the public
D9 packet in place. Integer determinant identities and finite-field reductions.
"""
from pathlib import Path
from itertools import combinations, permutations
from functools import lru_cache
from math import prod
from fractions import Fraction
from time import process_time
import gzip, json, random, sys, zipfile
import numpy as np

HERE = Path(__file__).resolve().parent
MATERIALS = next(p for p in HERE.parents if p.name == "I8-workspace").parent
D9 = MATERIALS / "I8/2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip"
P = int(sys.argv[1]) if len(sys.argv) > 1 else 1009
NWORDS = int(sys.argv[2]) if len(sys.argv) > 2 else 15
E = np.eye(4, dtype=np.int64)
PERMS = np.array(list(permutations(range(8))), dtype=np.int16)
def det(a,b,c,d):
    value = 0
    for i,j in combinations(range(4),2):
        k,l = [x for x in range(4) if x not in (i,j)]
        value = value + (-1)**(i+j-1)*(a[...,i]*b[...,j]-a[...,j]*b[...,i])*(c[...,k]*d[...,l]-c[...,l]*d[...,k])
    return value
def load():
    with zipfile.ZipFile(D9) as z:
        fixed = json.loads(gzip.decompress(z.read("d9-fixed-inputs.json.gz")))
        buf = z.read("d9-ordinary-cubic-frames.bin")
        mixed = json.loads(z.read("d9-mixed-result.json"))
    data = np.frombuffer(buf, dtype="<i4", offset=4).reshape(262,148)[:,:64].reshape(262,8,8).astype(np.int64)
    assert (data[:,:,:4] == data[0,:,:4]).all()
    def mod(s):
        f = Fraction(s)
        return f.numerator * pow(f.denominator,-1,P) % P
    cov = np.array([int(x)%P for x in fixed["raw_integer_covector"]])
    source = np.array(list(map(mod,mixed["physical_rows"])))
    return fixed,data[0,:,:4],data[:,:,4:],cov,int(cov @ source % P)
def matching(p):
    return tuple(sorted(tuple(sorted(p[i:i+2])) for i in range(0,8,2)))
def setup(h,a):
    maps = [matching(tuple(map(int,p))) for p in PERMS]
    keys = sorted(set(maps)); positions={k:i for i,k in enumerate(keys)}
    imap = np.array([positions[t] for t in maps]); assert len(keys)==105
    # Integer cofactors of the pure momentum determinants. Third/fourth arrays
    # supply the momentum factors; their permuted slot sets define a word.
    cofs=[]; pure=[]; reads=[]
    for i in range(8):
        other = [j for j in range(8) if j!=i]
        k = np.vstack([h[other],-h[other].sum(axis=0)])
        c3=np.zeros((8,8,8,4),dtype=np.int64); c4=np.zeros((8,8,8,8),dtype=np.int64)
        for t in permutations(range(8),3):
            c3[t]=det(E,*k[list(t)])
        for t in permutations(range(8),4):
            c4[t]=det(*k[list(t)])
        cofs.append(c3); pure.append(c4)
        # Charges enter with opposite orientation, normalized by 1/8.
        # Only the two charged pivot choices survive. Sum the four polarizations
        # before evaluating. The surviving horizontal potential in the special
        # pair is a_i[q] h_i - h_i[q] a_i. The net prefactor is 4/8.
        rc=np.empty((262,105,4),dtype=np.int64)
        for n,m in enumerate(keys):
            j=next(x for x,y in m if y==7)
            count=np.ones(262,dtype=np.int64)
            for x,y in m:
                if y!=7:
                    count=count*(det(k[x],a[:,other[x]],k[y],a[:,other[y]])%P)%P
            for q in range(4):
                v=a[:,i,q,None]*h[i]-h[i,q]*a[:,i]
                rc[:,n,q]=count*(det(k[7],v,k[j],a[:,other[j]])%P)%P
        reads.append(rc)
    return imap,cofs,pure,np.stack(reads,axis=1)
def column(word,prep):
    imap,cofs,pure,reads=prep
    V=PERMS.T
    tri,aa,bb=word
    idx1=tuple(V[j] for j in tri);idx2=tuple(V[j] for j in aa);idx3=tuple(V[j] for j in bb)
    coeffs=np.zeros((8,105,4),dtype=np.int64)
    for i in range(8):
        f=(pure[i][idx2]*pure[i][idx3])%P
        for q in range(4):
            val=cofs[i][idx1+(q,)]*f%P
            np.add.at(coeffs[i,:,q], imap, val)
    return (reads.reshape(262,-1) @ (coeffs.ravel()%P))%P*pow(2,-1,P)%P
def main():
    start=process_time();fixed,h,a,cov,source=load();prep=setup(h,a)
    randomizer=random.Random(945911);entries=[];cols=[]
    for n in range(NWORDS):
        word=[sorted(randomizer.sample(range(8),r)) for r in (3,4,4)]
        col=column(word,prep); val=int(cov @ col % P)
        if np.any(col):
            entries.append(dict(number=n,word=word,nonzero_rows=int(np.count_nonzero(col)),separating_read=val))
            cols.append(col)
        if val and len(sys.argv)<4:
            break
    print(json.dumps(dict(prime=P,source=source,words=n+1,nonzero=entries[:20],cpu_seconds=round(process_time()-start,3))),flush=True)
    if cols:
        result=dict(prime=P,source=source,words=n+1,entries=entries,columns=np.array(cols).tolist())
        (HERE/("absolute-"+str(P)+".json")).write_text(json.dumps(result,separators=(",",":"))+"\n",encoding="ascii")
if __name__=="__main__": main()
