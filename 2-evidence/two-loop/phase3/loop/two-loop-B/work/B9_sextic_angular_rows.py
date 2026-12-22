"""Four first-normal sextic reads annihilating every ambient angular term after four-plane alignment."""
from B9_sextic_transverse_recheck import *
from verify_six_wave_lift import operator_on_vector
def primitive(v):
    J=fmpq_mat([[0,0,0,1],[0,0,1,0],[0,-1,0,0],[-1,0,0,0]])
    B=fmpq_mat(4,4)
    for i,j,d in v:B[i,j]=d;B[j,i]=-d
    M=B*J.inv();assert M.transpose()*J==J*M and sum(M[i,i] for i in range(4))==0
    return [[int(M[i,j]) for j in range(4)] for i in range(4)]
def ops(M,side):
    ioff,joff=(0,4) if side else (4,0)
    return [(M[i][j],((True,r+ioff+i),(False,r+joff+j))) for r in (0,8) for i in range(4) for j in range(4)
            if M[i][j]]
def cols(vs,ms):
    return fmpq_mat([[str(v.get(m,0)) for v in vs] for m in ms])
def main():
    inp=W/'B9-sextic-transverse-recheck.json';s=json.loads(inp.read_bytes())
    gen=[ops(primitive([(0,i,1)]),side) for i in (1,2) for side in (0,1)]
    gen.append(ops(primitive([(0,3,1),(1,2,-1)]),1))
    out={}
    for k,comp in s['fibres'].items():
        ms=comp['masks'];vs=[{int(m):Q(t) for m,t in w.items()} for w in comp['vectors']]
        eq=constraints(gen,vs);sol=exact_kernel(eq,len(vs));assert len(sol)==2
        above=[combine(c,vs) for c in sol]
        v=cols(above,ms)
        ks=exact_kernel([{j:Q(str(v[j,i])) for j in range(6) if v[j,i]} for i in range(2)],6)
        assert len(ks)==4
        scale=fmpq_mat([[str(z.get(i,0)) for i in range(6)] for z in ks])
        assert scale.rank()==4 and (scale*v).rank()==0 and (scale*cols(vs,ms)).rank()==4
        out[k]={'masks':ms,'ambient_columns':[[str(v[i,j]) for j in range(2)] for i in range(6)],
                'four_rows':[[str(scale[i,j]) for j in range(6)] for i in range(4)],
                'kinematic_factor':s['geometry']['order_one_polynomials']['3' if k=='4,2' else '4']['value']}
    f=W/'B9-sextic-angular-rows.json'
    f.write_text(json.dumps(dict(cases=out,checks='two Spin7 vector columns, four independent quotient rows at either chirality',
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),inp,
                 W/'B9_sextic_transverse_recheck.py',W/'B9-sextic-transverse.json')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(out,hashlib.sha256(f.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
