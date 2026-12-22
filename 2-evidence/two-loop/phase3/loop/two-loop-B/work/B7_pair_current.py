"""Pair sparse first-velocity physical ghost currents with the B7 shifted-slot duals."""
from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict
from itertools import combinations
from functools import cache
from hashlib import sha256
import json,sys
from B6_ordinary_check import fast_one,sgn
from B6_homotopy import direct
W=Path(__file__).resolve().parent
def get_rows(group,raised):
    if group=='3330' and raised==3:
        payload=json.loads((W/'B7-3330-high.json').read_bytes());row=defaultdict(dict)
        for d,k,c in payload['terms']:row[d][k]=Q(c)
        return [row]
    if group=='3210' and raised==1:items=json.loads((W/'B7-3210-small.json').read_bytes())['rows']
    elif group=='3222' and raised==2:items=json.loads((W/'B7-3222-velocity.json').read_bytes())['rows']
    elif raised==1:items=json.loads((W/'B7-small-velocity.json').read_bytes())['groups'][group]
    elif raised==2 and group=='3321':items=json.loads((W/'B7-middle-velocity.json').read_bytes())['rows']
    else:raise ValueError((group,raised))
    rows=[]
    for item in items:
        v=defaultdict(dict);v[-1]={k:Q(c) for k,c in item['y']}
        for j,k,c in item['z']:v[j][k]=Q(c)
        rows.append(v)
    return rows
def eval_current(group,raised,terms):
    # Each monomial is [channel (-1=y, 0..6=z), index in the octet of
    # common ghosts, uint32 exterior word in slot-major order, coefficient].
    rows=get_rows(group,raised);values=[Q(0) for _ in rows]
    for chan,ghost,word,coef in terms:
        assert -1<=chan<7 and 0<=ghost<8 and 0<=word<2**32
        for j,row in enumerate(rows):values[j]+=Q(coef)*fast_one(ghost,word,row.get(chan,{}))
    return values
def direct_one(i,word,z):
    # A termwise triple sum independently expands the two shears. Unlike
    # fast_one it never uses the beta weights or their closed factorial form.
    x=word&255;hi=word>>8;ib=1<<i
    if not x&ib:return Q(0)
    total=Q(0)
    for dest,c in z.items():
        b=dest&255;final=dest>>8
        if hi&~final or b&~(x^ib):continue
        move=final^hi;flav=[j%8 for j in range(24) if move>>j&1]
        if len(flav)!=len(set(flav)) or sum(1<<j for j in flav)!=x^ib^b:continue
        swaps=sum(a>k for j,a in enumerate(flav) for k in flav[j+1:])
        total+=c*direct(x,i,b)*sgn(move,hi)*(-1)**swaps
    return total
def controls():
    checks={}
    for g,k in [('3111',1),('3321',1),('3210',1),('3222',2)]+([('3321',2)] if (W/'B7-middle-velocity.json').exists() else [])+([('3330',3)] if (W/'B7-3330-high.json').exists() else []):
        counts=[]
        for row in get_rows(g,k):
            channel_counts=[]
            for chan,zz in sorted(row.items()):
                if not zz:continue
                count=0
                for w,c in zz.items():
                    b=w&255;high=w>>8
                    i=next(j for j in range(8) if not b>>j&1)
                    word=w|(1<<i)
                    a=fast_one(i,word,zz);d=direct_one(i,word,zz);assert a==d
                    if a:count+=1
                    # Move one exterior generator away from a high leg to
                    # the shifted low one. This probes a nontrivial shear.
                    h=next((j for j in range(24) if high>>j&1 and not ((word&255)>>(j%8)&1)),None)
                    if h is not None:
                        word=(word^(1<<(8+h)))|(1<<(h%8))
                        a=fast_one(i,word,zz);d=direct_one(i,word,zz);assert a==d
                        if a:count+=1
                    if count>=3:break
                channel_counts.append([chan,count])
            counts.append(channel_counts)
        checks[f'{g}/{k}']=counts
    print('direct first-velocity double-shear controls',checks,flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:controls()
    else:
        g,k,path=sys.argv[1:];print(json.dumps(list(map(str,eval_current(g,int(k),json.loads(Path(path).read_bytes()))))))
