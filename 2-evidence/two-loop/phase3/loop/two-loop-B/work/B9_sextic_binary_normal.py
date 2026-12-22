"""A nondegenerate two-plane with three hard momenta on each null line for the six-wave volume jet."""
from B9_sextic_three_joint import *
def row_ops(om,offset):
    opp=(7,6,5,4,3,2,1,0);sg=(1,1,-1,-1,-1,-1,1,1)
    cre=[];ann=[]
    for m,z in om.items():
        i,j=(t for t in range(8) if m>>t&1)
        cre.append((z,((True,i+offset),(True,j+offset))))
        ann.append((z*sg[i]*sg[j],((False,opp[i]+offset),(False,opp[j]+offset))))
    return cre,ann
def main():
    st=json.loads((W/'B9-sextic-transverse-recheck.json').read_bytes())
    ini=json.loads((W/'B9-sextic-three-normal.json').read_bytes())
    rec=st['geometry']['order_one_polynomials']
    L=[[3,4,0,0,0,5],[0,0,13,5,12,0]]
    e=[Q(x,5) for x in [4,-3,0,0,0,0]];f=[Q(x,13) for x in [0,0,0,12,-5,0]]
    assert all(dot(x,y)==0 for x in L for y in L+[e,f])
    assert (dot(e,e),dot(f,f),dot(e,f))==(1,-1,0)
    fr={q:list(map(str,values(L,e,f,r))) for q,r in rec.items()}
    assert all(Q(r[1]) and not Q(r[0]) and not Q(r[2]) for r in fr.values())
    pools=[];summary={}
    for k,m in st['fibres'].items():
        raw=[{int(a):Q(x) for a,x in v.items()} for v in m['vectors']]
        vs=[combine({int(a):Q(x) for a,x in p.items()},raw) for p in ini['extreme_tests'][k]['kernels']]
        mid=[lower(v,1) for v in vs]
        eq=[]
        for j,om in enumerate(omega()):
            arr=[vec0(z) for z in mid] if j else mid
            for o in (0,8):
                a,b=row_ops(om,o)
                eq.extend(constraints([b if k=='4,2' else a],arr))
        sol=exact_kernel(eq,len(vs))
        rem=[combine(t,vs) for t in sol]
        pools.append([lower(v,1) for v in rem])
        obs=cols(rem,m['masks'])
        summary[k]={'remain':len(sol),'six_mask_columns':[[str(obs[i,j]) for j in range(obs.ncols())] for i in range(obs.nrows())],
                  'coefficients':[{str(i):str(z) for i,z in v.items()} for v in sol]}
    mix={}
    for sgn in (1,-1):
        eq=[]
        for j,om in enumerate(omega()):
            a,b=(pools[0],pools[1]) if not j else tuple([vec0(y) for y in pool] for pool in pools)
            for o in (0,8):
                cr,_=row_ops(om,o);_,an=row_ops(om,8-o)
                eq.extend(equations(apply_maps(a,cr)+[{m:sgn*z for m,z in t.items()} for t in apply_maps(b,an)]))
        mix[sgn]=len(exact_kernel(eq,len(pools[0])+len(pools[1])))
    o=W/'B9-sextic-binary-normal.json'
    o.write_text(json.dumps(dict(soft_legs=0,L=L,rows_e=[str(x) for x in e],rows_f=[str(x) for x in f],
        kinematic=fr,candidates=summary,middle_common_sign_dimensions=mix,inputs={
        p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9-sextic-three-joint.json',
            W/'B9_sextic_three_normal.py',W/'B9_sextic_three_joint.py',W/'B9-sextic-transverse-recheck.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print(fr,summary,mix,hashlib.sha256(o.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
