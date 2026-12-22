"""Combine the two distinct raised-low open edges on 3111 and 3321 B1 over Q."""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
import json
W=Path(__file__).resolve().parent
def main():
    assert not any((w/f).exists() for w in (W.parent,W.parent.parent) for f in ('STOP','PAUSE'))
    files={};bb=W.parent.parent/'two-loop-B'/'work'
    def get(n,where=W):
        f=where/n;b=f.read_bytes();files[n]=sha256(b).hexdigest();return json.loads(b.decode('utf-8-sig'))
    y=get('A0011-3111-low-spinor.json');z=get('A0011-3111-low-graviton.json')
    ep=get('A0011-3111-low-exchange.json');eq=get('A0011-3111-low-graviton-exchange.json')
    cc=get('A0011-coupled-control.json');assert set(cc['minimal_controls'])=={'3321','3111'}
    flags=get('B7-hard-flags.json',bb);assert flags['3111/1-']['flags']==flags['3111/1+']['flags'][:2]
    def total(z,k,i,beta):
        vals=[v[i] for key,v in z['roots'].items() if key.startswith(f'{k}/{beta}/')]
        return [sum(map(Q,col)) for col in zip(*vals)]
    out={}
    for mode,sg,inds in [('even',-1,range(4)),('odd',1,range(2))]:
        out[mode]=[]
        for k in inds:
            rows=[]
            for r in (0,1):
                sums=[]
                for b in (1,-2):
                    p=total(y,k+1,r,b);q=total(z,k,r,b)
                    assert p==list(map(Q,y['summary'][str(k+1)][r])) and q==list(map(Q,z['summary'][str(k)][r]))
                    inner=sum(total(ep,k+1,r,b))+sum(total(eq,k,r,b))
                    assert inner==Q(ep['summary'][str(k+1)][r])+Q(eq['summary'][str(k)][r])
                    sums.append([a+b for a,b in zip(p,q)]);sums[-1][-1]+=inner
                assert sums[0]==sums[1];rows.append(sums[0])
            out[mode].append([str(2*a+sg*b) for a,b in zip(*rows)])
    low=get('A0011-B1-low-spinor.json')['minimal_and_higher_h0_h1'][1]
    g=get('A0011-3321-low-graviton.json');gx=get('A0011-3321-low-graviton-exchange.json')
    sums=[]
    for beta in (1,-2):
        a=total(g,0,1,beta);a[0]+=Q(low[0]);a[1]+=Q(low[1]);a[8]+=sum(total(gx,0,1,beta));sums.append(a)
    assert sums[0]==sums[1]
    sign=get('B7-B1-coupled.json',bb);assert sign['trace_multiplier']==7 and len(sign['marked_six_index_first_polarization'])==6
    files[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    return dict(columns=[*[f'h{k}' for k in range(8)],'GX contact plus marked-first inner'],source='complete raised-k1 attachment only',B1_3321=list(map(str,sums[0])),first_higher_3111=out,inputs=files)
if __name__=='__main__':print(json.dumps(main(),indent=1))
