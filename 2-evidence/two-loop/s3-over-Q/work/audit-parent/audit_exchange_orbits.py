"""Independent orbit enumeration and audits of the frozen exchange signs."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,permutations,product
from pathlib import Path
from random import Random
from math import prod
import hashlib,json,os,sys,time
root=Path(__file__).resolve().parent
work=root/'exchange-work'
sys.path.insert(0,str(work))
import i8theta as mod

def guard():
    assert os.getpriority(os.PRIO_PROCESS,0)==19 and len(os.sched_getaffinity(0))==1
    assert not (root/'inbox/STOP').exists()
def parity(seq):
    return (-1)**sum(x>y for j,x in enumerate(seq) for y in seq[j+1:])
def swap_paths(shape):
    return next(((i,j) for i,j in combinations(range(3),2) if shape[i]==shape[j]),None)
def permute_paths(items,pair):
    if pair is None:return tuple(items)
    i,j=pair
    return tuple(items[j] if k==i else items[i] if k==j else items[k] for k in range(3))
def actions(shape):
    return ('I','R','S','RS') if swap_paths(shape) else ('I','R')
def images(p,pair):
    # Tuple-of-tuples order agrees with flat order because all block lengths stay fixed.
    rev=(p[0][::-1],p[1][::-1],p[2][::-1])
    if pair is None:return (p,rev)
    return (p,rev,permute_paths(p,pair),permute_paths(rev,pair))
def tau(p):
    return tuple(tuple(17-x if x>=8 else x for x in row) for row in p)
def mapped_path(a,pair):
    return (pair[0]+pair[1]-a) if pair and a in pair else a
def mapped_coloring(t,shape,action):
    left,right,paths=t
    pair=swap_paths(shape) if 'S' in action else None
    def hub(h):
        return (h[0],mapped_path(h[1],pair)) if h[0]=='BF' else h
    def reverse(path):
        return tuple({'Sm':'Sp','Sp':'Sm'}.get(x,x) for x in reversed(path))
    if 'R' in action:
        left,right=right,left
        paths=tuple(reverse(v) for v in paths)
    return hub(left),hub(right),permute_paths(paths,pair)

def wick(t):
    # Vertex order may be chosen arbitrarily for even pairs.
    h1,h2,paths=t
    sizes=list(map(len,paths));pairs=[];single=[]
    for side,h in enumerate((h1,h2)):
        if h[0]=='BF':
            pairs.append([(a,side*sizes[a]) for a in range(3) if a!=h[1]])
    for a,path in enumerate(paths):
        for j,k in enumerate(path):
            if k=='B':pairs.append([(a,j),(a,j+1)])
            if k=='Sp':single.append((a,j))
            if k=='Sm':single.append((a,j+1))
    assert len(pairs)==6 and len(single)==1
    seq=[e for pp in pairs for e in pp]+single
    assert len(set(seq))==13
    return parity(seq),pairs

def all_signs(shape):
    m=tuple(i-1 for i in shape)
    colors=set(mod.valid_patterns(shape))
    edges=[(a,j) for a in range(3) for j in range(shape[a])]
    out=[]
    for action in actions(shape):
        pair=swap_paths(shape) if 'S' in action else None
        def ep(e):
            a,j=e
            return mapped_path(a,pair),m[a]-j if 'R' in action else j
        sign=parity(list(map(ep,edges)))
        dsg=(-1)**(sum(n*(n-1)//2 for n in m) if 'R' in action else 0)
        if pair:dsg*=(-1)**(m[pair[0]]**2+5)
        assert sign==dsg
        negative=0
        for t in colors:
            mt=mapped_coloring(t,shape,action)
            assert mt in colors and mapped_coloring(mt,shape,action)==t
            s,pairs=wick(t);sn,_=wick(mt)
            local=prod(1 if ep(x)<ep(y) else -1 for x,y in pairs)
            assert s==mod.sigma(shape,*t) and sn==mod.sigma(shape,*mt)
            assert sn==local*sign*s
            negative+=local<0
        out.append(dict(action=action,edge_sign=sign,jacobian_sign=dsg,colors=len(colors),negative_BF=negative))
    return out

def currents(shape,placement,action):
    pair=swap_paths(shape) if 'S' in action else None
    def norm(t):
        return [F(v,sum(t)) for v in t]
    x=norm([3,7,11])
    lam=[norm([j+2+a for j in range(n)]) for a,n in enumerate(shape)]
    mom=mod.MOM.tolist()
    def calc(p,lm,xx):
        prefix=[];bm=[]
        for ids,ll in zip(p,lm):
            z=[(0,)*5]
            for index in ids:z.append(tuple(a+b for a,b in zip(z[-1],mom[index])))
            prefix.append(z)
            bm.append([sum(a*c[d] for a,c in zip(ll,z)) for d in range(5)])
        total=list(map(sum,zip(*bm)))
        return [[tuple(t[d]+xx[i]*total[d]-bm[i][d] for d in range(5)) for t in z] for i,z in enumerate(prefix)]
    p1=images(placement,swap_paths(shape))[actions(shape).index(action)]
    new_lam=permute_paths([row[::-1] if 'R' in action else row for row in lam],pair)
    base=calc(placement,lam,x)
    wanted=permute_paths([[tuple(-u for u in t) for t in row[::-1]] if 'R' in action else row for row in base],pair)
    assert tuple(calc(p1,new_lam,permute_paths(x,pair)))==wanted

def census():
    guard()
    rng=Random(202611270645)
    results=[]
    for shape in mod.SHAPES:
        guard()
        pair=swap_paths(shape); group=actions(shape)
        counter=Counter();keep=defaultdict(list);fixed=0
        # Enumerate all ordered versions of the package's nonzero path assignments.
        for assignment in mod.assignments(shape):
            orders=[tuple(permutations(q)) for q in assignment]
            for p in product(*orders):
                if p!=min(images(p,pair)):continue
                raw=tau(p)
                ims=images(raw,pair)
                assert len(set(ims))==len(group)
                dest=min(ims)
                action=group[ims.index(dest)]
                fixed+=dest==p
                counter[action]+=1
                number=counter[action]
                if number<=4:keep[action].append(p)
                else:
                    r=rng.randrange(number)
                    if r<4:keep[action][r]=p
        sample=[]
        for action,ps in sorted(keep.items()):
            for p in ps:
                assert mod.canonical(shape,p)
                q=min(images(tau(p),pair))
                assert q==min(mod.orbit(shape,tau(p))) and p==min(images(tau(q),pair))
                currents(shape,p,action)
                rows=rng.sample(range(262),3)
                sample.append(dict(action=action,p=p,partner=q,rows=rows))
        results.append(dict(shape=shape,counts=dict(counter),fixed=fixed,signs=all_signs(shape),sample=sample))
        print(shape,dict(counter),'fixed',fixed,'sample',len(sample),flush=True)
    (work/'orbit-census.json').write_text(json.dumps(results,indent=2)+'\n')
if __name__=='__main__':census()
