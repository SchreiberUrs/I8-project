"""Compare the parity exchange of the two first-height sextic flag types to their three-plane matching."""
from B9_sextic_three_joint import *
def star(m):
    occ=[i for i in range(16) if m>>i&1]
    comp=[i for i in range(16) if not m>>i&1]
    opp=(7,6,5,4,3,2,1,0);sg=(1,1,-1,-1,-1,-1,1,1)
    out=[8*(1-i//8)+opp[i%8] for i in comp]
    return mask(out),sign(occ+comp)*sign(out)*prod(sg[i%8] for i in comp)
def mir(v):
    r=Counter()
    for m,z in v.items():
        t,s=star(m);r[t]+=s*z
    return {m:z for m,z in r.items() if z}
def main():
    A=W/'B9-sextic-three-joint.json';R=W/'B9-sextic-transverse-recheck.json'
    j=json.loads(A.read_bytes());k=json.loads(R.read_bytes())['fibres']
    q=json.loads((W/'B9-sextic-three-normal.json').read_bytes())
    pools=[]
    for s in ('4,2','6,4'):
        v=[{int(m):Q(c) for m,c in y.items()} for y in k[s]['vectors']]
        vs=[combine({int(i):Q(c) for i,c in u.items()},v) for u in q['extreme_tests'][s]['kernels']]
        pools.append(vs)
    ms=k['6,4']['masks'];hi=cols(pools[1],ms);mv=cols([mir(v) for v in pools[0]],ms)
    both=list(sorted(set().union(*(set(v) for v in pools[1]+[mir(v) for v in pools[0]]))))
    choice=next(idx for idx in combinations(range(len(ms)),3)
                if fmpq_mat([hi.tolist()[i] for i in idx]).det())
    T=fmpq_mat([hi.tolist()[i] for i in choice]).inv()*fmpq_mat([mv.tolist()[i] for i in choice])
    assert cols(pools[1],both)*T==cols([mir(v) for v in pools[0]],both)
    K=[{int(i):Q(c) for i,c in d.items()} for d in j['kernel']]
    lo=fmpq_mat([[str(v.get(i,0)) for v in K] for i in range(3)])
    gx=fmpq_mat([[str(v.get(i+3,0)) for v in K] for i in range(3)])
    G=gx*lo.inv()
    ang=G.inv()*T
    o=W/'B9-sextic-mirror.json'
    o.write_text(json.dumps(dict(mirror=[[str(v) for v in row] for row in T.tolist()],
        three_plane_relation=[[str(v) for v in row] for row in G.tolist()],
        comparison=[[str(v) for v in row] for row in ang.tolist()],characteristic=str(ang.charpoly()),
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),A,R,W/'B9-sextic-three-normal.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print('compare',ang,ang.charpoly(),hashlib.sha256(o.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
