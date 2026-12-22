"""Archive calibrated physical y+seven trace unraised-spinor constituent flags."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as Q
import json
W=Path(__file__).resolve().parent
def main(mark,count):
    assert not any((d/f).exists() for d in (W.parent,W.parent.parent) for f in ('STOP','PAUSE'))
    p=W/f'A0011-3111-mark{mark}-spinor.json';d=json.loads(p.read_bytes())
    required=sorted(k for k in d['roots'] if int(k.split('/')[0])<=count)
    pieces={k:d['roots'][k] for k in required};assert len(pieces)==6+24*count
    def s(k,ch,beta,r):
        return [sum(Q(v) for v in col) for col in zip(*[pieces[f'{k}/{ch}/{beta}/{i}'][r] for i in range(7) if i!=mark])]
    minimal=[s(0,'y',1,r) for r in (0,1)]
    assert [[str(v) for v in row] for row in minimal]==d['summary']['0/y']
    vals={};final={}
    for k in range(1,count+1):
        vv=[]
        for r in (0,1):
            u=s(k,'y',1,r);v=s(k,'z',1,r)
            assert u==s(k,'y',-2,r) and v==s(k,'z',-2,r)
            vv.append([x+y for x,y in zip(u,v)])
        vals[k]=vv
    for name,eps,last in [('even',-1,count),('odd',1,min(count,2))]:
        final[name]=[[str(2*a+eps*b) for a,b in zip(*vals[k])] for k in range(1,last+1)]
    return dict(mark=mark,physical_scope='unraised gravitino homogeneous and GX contact only',flags=count,first_higher_3111=final,
        inputs=d['inputs'],source_subset_sha256=sha256(json.dumps(pieces,sort_keys=True,separators=(',',':')).encode()).hexdigest(),calibration_and_roots=pieces,
        assembly_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
if __name__=='__main__':
    import sys
    print(json.dumps(main(*map(int,sys.argv[1:])),separators=(',',':')))
