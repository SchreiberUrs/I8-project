"""A two-projector direct test at the six scheduled nodes and three symmetric regulators."""
from rank_three_angular_potential import *
from hashlib import sha256
import json,sys
def run(save):
    assert ADAPTED and '--balanced' in sys.argv
    rec=load('rank-three-angular-rule.json');ss=list(map(Q,rec['angular_s']));ww=list(map(Q,rec['angular_weights']));xx=list(map(Q,rec['split_weights']))
    cfg=([(0,4,6),(5,0,4),(6,1,4),(1,5,7),(3,0,7)],[5,3],[4,2,7])
    defs=[(0,0,cfg,1),(0,0,([(0,2,6),(1,3,5),(2,0,6),(3,0,4),(4,3,6)],(0,2),(5,6,7)),0)]
    out=[]
    for row,j,arg,extra in defs:
        main=[];alt=[];strict=sector(*geom(row,j,0,Q(0),split=1),*arg,'main',Q(0),extra)
        for x in (1,2,3):
            mz=[];az=[]
            for s in ss:
                K,C=geom(row,j,x,s);mz.append(sector(K,C,*arg,'main',s,extra));az.append(sector(K,C,*arg,'alt',s,extra))
            main.append(mz);alt.append(az)
        AA=[sum(v*f[i] for v,f in zip(xx,alt)) for i in range(6)];Y=[sum(v*f[i] for v,f in zip(xx,main)) for i in range(6)]
        got=sum(w*(m-a) for w,m,a in zip(ww,Y,AA));assert not any(AA) and got==strict
        assert len(set(s*v for s,v in zip(ss,alt[0])))==1
        assert all(a==alt[0] for a in alt)
        if extra:
            assert main[0][0]!=main[0][1];assert all((v-main[0][0])*(ss[1]-ss[0])==(main[0][1]-main[0][0])*(s-ss[0]) for s,v in zip(ss,main[0]))
        out.append(dict(row=row,axis=j,projectors=1+bool(extra),angular_main_sums=list(map(str,Y)),one_split_first_two=list(map(str,main[0][:2])),common_alternate_residue=str(ss[0]*alt[0][0]),returned=str(got),strict=str(strict)))
    print(json.dumps(out,indent=2),flush=True)
    if save:(hc.HERE/'rank-three-balanced-control.json').write_text(json.dumps(dict(upper_rule_sha256=sha256((hc.HERE/'rank-three-angular-rule.json').read_bytes()).hexdigest(),controls=out),indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)


