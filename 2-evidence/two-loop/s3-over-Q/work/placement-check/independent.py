"""Canonical theta evaluator. The only external numerical input is the released fixture."""
import ctypes
from functools import lru_cache
from itertools import product
from math import factorial
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
SHAPES=((1,6,6),(2,5,6),(3,4,6),(3,5,5),(4,4,5))
FIXTURE=np.load(ROOT/"frozen"/"released_tests.npy",allow_pickle=False).astype(np.int32)
assert FIXTURE.shape==(262,8,8) and np.all(FIXTURE[:,:,:4]==FIXTURE[0,:,:4])
MOM=np.zeros((10,5),dtype=np.int32)
MOM[:8,:4]=FIXTURE[0,:,:4]
MOM[8,4]=1
MOM[9]=-MOM[:9].sum(axis=0)
POLS=np.ascontiguousarray(FIXTURE[:,:,4:])

def parity(word):
    return (-1)**sum(x>y for i,x in enumerate(word) for y in word[i+1:])

def determinant(rows):
    a=[list(map(int,row)) for row in rows]
    sign=prev=1
    for t in range(len(a)-1):
        pivot=next((j for j in range(t,len(a)) if a[j][t]),None)
        if pivot is None:return 0
        if pivot!=t:a[t],a[pivot]=a[pivot],a[t];sign=-sign
        for j in range(t+1,len(a)):
            for k in range(t+1,len(a)):
                numerator=a[t][t]*a[j][k]-a[j][t]*a[t][k]
                assert numerator%prev==0
                a[j][k]=numerator//prev
        prev=a[t][t]
    return sign*a[-1][-1]

def jac(place):
    return determinant([np.r_[a*MOM[l],b*MOM[l]] for path,(a,b) in zip(place,((-2,1),(1,-2),(1,1))) for l in path])

@lru_cache(None)
def colors(shape,slot):
    # Bit e is 1 when the left endpoint of geometric edge e is a vector.
    paths=[];start=0
    for count in shape:
        paths.append(list(range(start,start+count)));start+=count
    patterns=[]
    for bits in product((0,1),repeat=13):
        left=[path[0] for path in paths if bits[path[0]]]
        right=[path[-1] for path in paths if not bits[path[-1]]]
        if len(left) not in (0,2) or len(right) not in (0,2):continue
        word=list(left);kinds=[]
        for path in paths:
            for i,j in zip(path,path[1:]):
                pair=([i] if not bits[i] else [])+([j] if bits[j] else [])
                if len(kinds)==slot:
                    if len(pair)!=1:break
                    kinds.append(2 if pair==[i] else 3);word+=pair+[13]
                else:
                    if len(pair)==1:break
                    kinds.append(0 if pair else 1);word+=pair
            else:continue
            break
        if len(kinds)!=10:continue
        word+=right
        assert sorted(word)==list(range(14))
        def hub(args,idx):
            return next((r for r,path in enumerate(paths) if path[idx] not in args),3) if args else 3
        patterns.append([hub(left,0),hub(right,-1),parity(word),*kinds])
    assert len(patterns)==4
    return patterns

@lru_cache(None)
def library(p):
    lib=ctypes.CDLL(str(ROOT/f"independent_{p}.so"))
    arr=np.ctypeslib.ndpointer(dtype=np.int32,flags='C_CONTIGUOUS')
    lib.evaluate.argtypes=[arr,arr,arr,arr,ctypes.c_int,arr,ctypes.c_int,ctypes.c_int,arr]
    lib.evaluate.restype=None
    return lib

def evaluate(shape,place,p=67108837,vectors=(8,9),measure=False,rows=slice(None),mutation=None):
    flat=tuple(l for path in place for l in path)
    assert sorted(flat)==list(range(10)) and tuple(len(path)+1 for path in place)==tuple(shape)
    lengths=np.int32(shape)-1
    pats=np.array([[v,*sum(colors(tuple(shape),flat.index(v)),[])] for v in vectors],dtype=np.int32)
    inputs=np.ascontiguousarray(POLS[rows]);out=np.zeros((len(vectors),len(inputs)),dtype=np.int32)
    library(p).evaluate(lengths,np.int32(flat),MOM,inputs,len(inputs),pats,len(vectors),int(measure),out)
    d=jac(place);sg=(-1)**int(lengths[1])
    if mutation=='absolute':d=abs(d)
    if mutation=='chart':sg=-sg
    if mutation=='volume':sg*=factorial(int(lengths[1]))
    return out.astype(np.int64)*(d*sg)%p

def canonical(place):
    choices=[tuple(map(tuple,place)),tuple(tuple(reversed(path)) for path in place)]
    for a,b in ((0,1),(1,2)):
        if len(place[a])==len(place[b]):
            for candidate in list(choices):
                trial=list(candidate);trial[a],trial[b]=trial[b],trial[a];choices.append(tuple(trial))
    return min(choices)

def exchange(place):
    return tuple(tuple(17-l if l>=8 else l for l in path) for path in place)

