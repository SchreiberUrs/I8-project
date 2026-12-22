"""Exhaustive metric contractions of alternating index blocks, up to sign.

Pairwise trace/gamma trace restrictions can be passed as forbidden edges.
No Fierz independence is assumed. Output labels precede contraction labels.
"""
from itertools import combinations_with_replacement

def graphs(degrees,forbidden=(),free_count=0):
    forbidden={tuple(sorted(x)) for x in forbidden};size=len(degrees)
    def rec(rem,i,edges):
        while i<size and rem[i]==0:i+=1
        if i==size:yield edges;return
        targets=[j for j in range(i+1,size) if rem[j] and (i,j) not in forbidden]
        if sum(rem[j] for j in targets)<rem[i]:return
        def distribute(k,left,rr,ee):
            if k==len(targets):
                if left==0:
                    r2=rr.copy();r2[i]=0;yield from rec(r2,i+1,ee)
                return
            j=targets[k]
            for n in range(min(left,rr[j])+1):
                r2=rr.copy();r2[j]-=n
                yield from distribute(k+1,left-n,r2,ee+[(i,j)]*n)
        yield from distribute(0,rem[i],rem.copy(),edges)
    for frees in combinations_with_replacement(range(size),free_count):
        rem=list(degrees);labs=['']*size
        for j,f in enumerate(frees):rem[f]-=1;labs[f]+=chr(97+j)
        if min(rem)<0:continue
        for edges in rec(rem,0,[]):
            ll=labs.copy()
            for k,(i,j) in enumerate(edges):
                ch=chr(97+free_count+k);ll[i]+=ch;ll[j]+=ch
            yield ll

if __name__=='__main__':
    for p,q in [(2,2),(5,5),(2,6),(6,6)]:
        print(p,q,sum(1 for _ in graphs([p,q,4,2,2,2,2],[(0,1),(3,4),(5,6)])),flush=True)
