"""Compare pair-divisor symbols with four-subset symbols on the same regular four-plane flag."""
from B9_pair_odd import *
from itertools import chain
def sumvec(vv,dim):
    x=[0]*dim
    for v in vv:x=plus(x,v)
    return x
def space(h,cb,edges,I):
    A=list(I);J=[i for i in range(10) if i not in I]
    mass=sumvec((edges[i,j] for i,j in combinations(A,2)),20)
    cut_ker=[[ (c[A[0]]-c[a])%3 for c in cb] for a in A[1:]]
    cc=null(cut_ker,5)
    pull=[edges[j,k] for j,k in combinations(J,2)]+[sumvec((edges[min(j,a),max(j,a)] for a in A),20) for j in J]
    piv={};assert pivadd(piv,mass);selected=[]
    for q in pull:
        if pivadd(piv,q):selected.append(q)
    assert len(cc)==len(J)-4 and len(selected)==3*(len(J)+1)-10
    return mass,cc,selected
def run():
    h=generic(83);cb,edges=frames(h);total={};new=[];rng=Random(224);leafs=[];base24=None
    clock=monotonic()
    for n in (2,4):
        subsets=list(combinations(range(10),n))
        if n==4:rng.shuffle(subsets)
        for I in subsets:
            if n==4 and (null([h[i] for i in I],4) or null([h[i] for i in range(10) if i not in I],4)):continue
            mass,cc,pull=space(h,cb,edges,I)
            triples=[ext(mass,v,w) for v,w in combinations(pull,2)]
            old=len(total)
            for j,c in enumerate(cc):
                for k,t in enumerate(triples):
                    if addrow(total,extrow(c,t)) and n==4:new.append([I,j,k,len(total)])
            if n==4 and old!=len(total):print(I,len(total),round(monotonic()-clock,1),flush=True)
            if len(total)==5700:break
        if n==2:
            base24=len(total)
            print('ordinary pair rank',base24,flush=True)
    f=Path(__file__).with_name('B9-mixed-incidence.json')
    f.write_text(json.dumps(dict(h=h,pair_rank=base24,augmented_rank=len(total),witnesses=new,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),Path(__file__).with_name('B9_pair_odd.py'),Path(__file__).with_name('B9_pair_symbols.py'))}),separators=(',',':'))+'\n')
    print('final',len(total),sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
