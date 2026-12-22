"""Check the two-twin orbit formula by exhaustive labelled route construction.
At six fields the two charged labels and both duplicated neutral pairs remain.
"""
from A0012_ordinary_routes import endpoint,transition,step,kinds,comps
from itertools import permutations
from collections import Counter
from time import perf_counter
import json
def main():
    t=perf_counter();n=6;F=(1<<n)-1
    p=(1,1,37,37,1369,-1445);assert sum(p)==0
    assert not ({p[i]+p[j] for i in range(n) for j in range(i)}&set(p))
    cuts=[sum(p[i] for i in range(n) if s>>i&1) for s in range(F+1)]
    perms=list(permutations(range(n)));zero=(0,0,0)
    def twin(z,g):
        if g&1:z=(z&~3)|((z&1)<<1)|((z&2)>>1)
        if g&2:z=(z&~12)|((z&4)<<1)|((z&8)>>1)
        return z
    tr=[[twin(z,g) for z in range(64)] for g in range(4)]
    res=[]
    for h in (0,1):
        dat=[(int(bool(m&32))*h,m.bit_count()-int(bool(m&32))*h,0) for m in range(64)]
        for edges in (n+2,n+3):
            ng=edges-3;generic={};numbers={}
            for lens in comps(ng):
                for w in perms:
                    seq=[1<<j for j in w]
                    if ng==n:blocks=[(0,0,seq)]
                    else:
                        blocks=[(seq[0],0,seq[1:]),(0,seq[0],seq[1:])]
                        blocks.extend((0,0,seq[:i]+[seq[i]|seq[i+1]]+seq[i+2:]) for i in range(n-1) if seq[i]<seq[i+1])
                    for L,R,ins in blocks:
                        x=endpoint(dat[L]);keys=[];ptr=0
                        for ax,count in enumerate(lens):
                            u=L if ax==2 else 0;s=[u]
                            for j in ins[ptr:ptr+count]:
                                u|=j;s.append(u);x=step(x,transition(dat[j],ax))
                            ptr+=count;keys.append(s)
                        flag=sum(1<<j for j,b in enumerate(kinds(x&endpoint(dat[R]))) if b)
                        if not flag:continue
                        key=tuple(tuple(sorted(0 if z==F else z for z in path)) for path in keys)
                        num=tuple(tuple(sorted(cuts[z] for z in path)) for path in keys)
                        generic[key]=generic.get(key,0)|flag;numbers[num]=numbers.get(num,0)|flag
            sets=[Counter() for g in range(4)];direct=Counter()
            for key,flag in generic.items():
                for g in range(4):
                    other=tuple(tuple(sorted(tr[g][z] for z in path)) for path in key)
                    assert generic[other]==flag
                    if key==other:
                        for j in range(4):sets[g][j]+=flag>>j&1
            for flag in numbers.values():
                for j in range(4):direct[j]+=flag>>j&1
            assert all(sum(s[j] for s in sets)==4*direct[j] for j in range(4))
            assert not any(sets[3].values()) and sets[1]==sets[2]
            res.append(dict(n=n,metric_legs=h,E=edges,generic=list(sets[0].values()),fixed_one=[sets[1][j] for j in range(4)],numeric=list(direct.values())))
    print(json.dumps(dict(rows=res,seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()
