"""Pointwise signed compact ordinary functional of each first-higher 3330 mark, including all physical screens."""
from B7_3330_slot_projectors import proj,qedges,qmap,physical,sg,Q,sha256,Path,json,W,cache
from B7_pair_current import get_rows,direct_one,fast_one
from itertools import product,combinations
from random import Random
ROW=get_rows('3330',3)[0]
KS=[(0,0),(3,1),(3,0),(3,0)]
@cache
def single(j,ch,m,which,ghost=-1):
    k,w=KS[j]
    local=ch if j==1 else -1
    d=2*k-m.bit_count()-2*int(local>=0)
    x={256*(local+1)+m:1}
    if ghost>=0:
        if which=='edge':return qedges(k,w,d,ghost,x)
        if which=='full':return proj(k,w,d-1,qmap(x,ghost,True))
        if which=='regular':return qmap(proj(k,w,d,x),ghost,True)
    assert ghost==-1
    return proj(k,w,d,x)
@cache
def trace(i,ch,key,literal):
    return (direct_one if literal else fast_one)(i,key,ROW.get(ch,{}))
def coeff(ch,word,mark,which='edge',literal=False):
    ms=[(word>>(8*j))&255 for j in range(4)]
    if sum(m.bit_count() for m in ms)+2*int(ch>=0)!=24:return Q(0)
    others=[single(j,ch,m,'spectator') if j!=mark else None for j,m in enumerate(ms)]
    if any(q=={} for q in others):return Q(0)
    sign=(-1)**sum(m.bit_count() for m in ms[:mark]);total=Q(0)
    for i in range(8):
        others[mark]=single(mark,ch,ms[mark],which,i)
        for (a,x),(b,y),(c,z),(d,t) in product(*(q.items() for q in others)):
            total+=x*y*z*t*trace(i,(b>>8)-1,a+((b&255)<<8)+(c<<16)+(d<<24),literal)
    return sign*total
def pack(ms):return sum(m<<(8*j) for j,m in enumerate(ms))
def example(ch,hs):
    occupied=[255^m for m in hs]
    # The low word for a diagonal jet contains the three sets of high holes,
    # except for the two unoccupied slots in the transverse seed.
    low=hs[0]|hs[1]|hs[2]
    if ch>=0:
        from B7_3330_slot_projectors import om
        for v in om[ch]:
            if low&v==v:low^=v;break
    return pack([low,*occupied])
def main():
    rng=Random(73183330);words=[(-1,pack([0,255,255,255]))]
    for i,seeds in ROW.items():
        if i>=0:words.append((i,next(iter(seeds))))
    # The three high marks, in every coupled y/z slice d=0,1,2 and open d=3.
    for ch in (-1,0,2,6):
        for j in range(3):
            for h in (2,3,4,5):
                for attempt in range(2):
                    s=list(range(8));rng.shuffle(s)
                    if ch>=0:
                        from B7_3330_slot_projectors import om
                        v=list(om[ch])[attempt%len(om[ch])]
                        s=sorted([u for u in s if v>>u&1])+[u for u in s if not v>>u&1]
                    ns=[1]*3;ns[j]=h
                    hs=[];off=0
                    for n in ns:hs.append(sum(1<<a for a in s[off:off+n]));off+=n
                    words.append((ch,example(ch,hs)))
    counts=[0]*4;records=[];phys_examples=0
    for ch,key in words:
        E=[coeff(ch,key,j,literal=True) for j in range(4)]
        F=[coeff(ch,key,j,'full') for j in range(4)]
        I=[coeff(ch,key,j,'regular') for j in range(4)]
        assert sum(I)==0,(ch,key,I)
        assert all(f==e+i for f,e,i in zip(F,E,I)),(ch,key,E,F,I)
        counts=[n+bool(v) for n,v in zip(counts,E)]
        phys_examples+=int(any(I))
        records.append([ch,key,list(map(str,E)),list(map(str,I))])
    assert counts[0] and all(counts[1:]) and phys_examples
    assert records[0][2]==['1','0','0','0']
    p=W/'B7-3330-ordinary-marks.json';p.write_text(json.dumps(dict(
        fixtures=records,nonzero_by_mark=counts,primitive_cancellation=phys_examples,
        inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),W/'B7_3330_slot_projectors.py',W/'B7-3330-high.json',W/'B7_pair_current.py')}),separators=(',',':'))+'\n')
    print(len(records),counts,phys_examples,sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:main()
    else:
        ch=int(sys.argv[1]);word=int(sys.argv[2],0)
        print([str(coeff(ch,word,j)) for j in range(4)])
