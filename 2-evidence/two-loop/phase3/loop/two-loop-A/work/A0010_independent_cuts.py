"""Independent B tensor implementation contracted with the unprojected A
detector weights at actual seven-wave soft roots. Discard only source jet
coordinates that cannot enter the requested coefficient of any tester."""
from A0010_flags import *
from A0010_chart import install
from A0010_native import enable
from pathlib import Path
import sys,json
def proper(j,i,th,fi,d):
    from B6_fulltensor import evaluate
    L,R,rf,pre,s=frame(j,i,4,th,XI,FLAGS[fi],d)
    names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)]
    pulls=[];needed=[];full=list(F.coords)
    for name in names:
        raw=pull_sectors(name,j,i,rf,s)
        target=(1 if name.startswith('psi') else 2,*F.shape_[1:])
        pieces=[]
        for b,w in enumerate(raw):
            w=F.mul(w,F.const(pre).v)*pow(840,-1,P)%P
            pairs=[(tuple(x-y for x,y in zip(target,c)),n) for n,c in enumerate(full)
                   if all(x>=y for x,y in zip(target,c)) and np.any(w[n])]
            needed.extend(q for q,n in pairs);pieces.append((pairs,w))
        pulls.append(pieces)
    if not needed:return [[0]*8 for _ in names]
    cap=tuple(map(max,zip(*needed)));LL,RR=F.pack(L),F.pack(R)
    F.setring(cap);lookup={q:i for i,q in enumerate(F.coords)}
    take=[full.index(a) for a in F.coords]
    def reset(v):
        z=np.empty(v.shape[1:],dtype=object)
        for ix in np.ndindex(z.shape):z[ix]=F.Q(v[(take,*ix)])
        return z
    H=evaluate(reset(LL),reset(RR));out=[]
    for pieces in pulls:
        vec=np.zeros(8,dtype=np.int64)
        for b,(pairs,w) in enumerate(pieces):
            if pairs:
                u,g=zip(*pairs);z=H[b][[lookup[q] for q in u]]
                assert z.shape[0]*z.shape[2]*(P-1)**2<2**63
                vec=(vec+np.einsum('jkc,jc->k',z,w[list(g)],optimize=False))%P
        out.append(vec.tolist())
    return out
def main(all_=False):
    install();enable();controls()
    sys.path.append(str(W.parents[1]/'two-loop-B/work'))
    # Include the largest nonzero attachment in each selected mark. Labels
    # depend only on the frozen direction/row table, and are printed below.
    marks=[3,6,5,4];out=[];count=0
    for fi in range(4):
        z=json.loads((W/f'A0010-3210-all-lower-flag{fi}.json').read_bytes())
        if len(z['summary'])<4:continue
        items=sorted(z['values'].items())
        if not all_:
            j=marks[fi]
            items=[max(((k,v) for k,v in items if k.startswith(str(j)+'-')),key=lambda kv:sum(x!=0 for r in kv[1]['values'] for x in r[1:]))]
        for k,v in items:
            controls();j,th,i=map(int,k.split('-'))
            a=proper(j,i,th,fi,v['direction'])
            assert a==[r[1:] for r in v['values']],(fi,k,a,v)
            if not all_:out.append(dict(flag=fi,attachment=k,columns=a))
            count+=1
    return dict(independent_source='B6_fulltensor.evaluate',count=count,probes=out)
if __name__=='__main__':print(json.dumps(main('--all' in sys.argv[1:]),indent=2))

