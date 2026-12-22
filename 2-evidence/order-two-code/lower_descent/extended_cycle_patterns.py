"""Metric contractions as multigraphs of antisymmetric index blocks.

All slots within each block are alternating. Edge multiplicities therefore
label every contraction, up to sign. No Clifford/Fierz independence claimed.
"""
from pathlib import Path
import json

def enumerate_patterns(p,r,t):
    degrees=[p,4,r,2,t,2]
    forbidden={(2,3),(4,5)} # gamma-trace contractions reduce to lower ranks
    result=[]
    def graphs(rem,i,edges):
        while i<len(rem) and rem[i]==0:i+=1
        if i==len(rem):
            yield edges;return
        targets=[j for j in range(i+1,len(rem)) if rem[j] and (i,j) not in forbidden]
        def distribute(k,left,rr,ee):
            if k==len(targets):
                if left==0:
                    rr=rr.copy();rr[i]=0
                    yield from graphs(rr,i+1,ee)
                return
            j=targets[k]
            for n in range(min(left,rr[j])+1):
                r2=rr.copy();r2[j]-=n
                yield from distribute(k+1,left-n,r2,ee+([(i,j)]*n))
        yield from distribute(0,rem[i],rem.copy(),edges)
    for free,d in enumerate(degrees):
        if not d:continue
        rem=degrees.copy();rem[free]-=1
        for edges in graphs(rem,0,[]):
            labels=[[] for _ in degrees];labels[free].append('a')
            for n,(i,j) in enumerate(edges):
                label=chr(ord('b')+n);labels[i].append(label);labels[j].append(label)
            result.append({'ranks':[p,r,t], 'free_block':free,
                           'blocks':[''.join(x) for x in labels]})
    return result

if __name__=='__main__':
    data={}
    for ranks in [(2,1,0),(5,0,0),(2,3,0),(2,2,1)]:
        rows=enumerate_patterns(*ranks);data[str(ranks)]=rows
        print(ranks,len(rows))
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n')
