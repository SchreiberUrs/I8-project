"""Move the k0 connection to the raised k1 leg via the top norm, then lift first velocity."""
from A0010_3210_row import cseed,sgn
from B7_small_velocity import normal_projection,Q,W
from B6_ordinary_check import fast_one
from flint import fmpq_mat
from collections import Counter,defaultdict
from random import Random
from pathlib import Path
from hashlib import sha256
import json
def norm(seed):
    # Take the transpose of the ordered product Q0...Q7 on the old three
    # high slots (k3,k2,k1). Only 12 remaining generators are relevant.
    u=Counter(seed)
    for i in range(8):
        v=Counter()
        for word,c in u.items():
            for j in range(3):
                h=1<<(8*j+i)
                if not word&h:continue
                m=word^h
                if (m&255).bit_count()<6 or ((m>>8)&255).bit_count()<4:continue
                v[m]+=c*sgn(h,m)
        u={k:y for k,y in v.items() if y}
    return {k:-c for k,c in u.items() if (k>>16).bit_count()<=2}
def full_q(word,D):
    # Input in old order [k0,k3,k2,k1]. Old shifted dual has only a vacuum at k0.
    y=Q(0)
    for j in range(4):
        for i in range(8):
            h=1<<(8*j+i)
            if not word&h:y+=sgn(h,word)*fast_one(i,word|h,D)
    return y
def run():
    seed=cseed();D={k<<8:v for k,v in seed.items()};raw=norm(seed);assert raw
    rng=Random(31990);coords=rng.sample(sorted(raw),min(12,len(raw)))
    for k in coords:assert full_q(255+(k<<8),D)==raw[k]
    for k in coords[:5]:assert full_q(127+(k<<8),D)==0
    holes,A,R,C=normal_projection();full=defaultdict(dict)
    for k,x in raw.items():
        lo=k>>16;h=(k&65535)+(255<<16)
        full[h][lo]=x*(-1)**(lo.bit_count()*(k&65535).bit_count())
    y={};z=[]
    for h,v in sorted(full.items()):
        for lo,c in v.items():
            if lo.bit_count()<2:y[lo+(h<<8)]=Q(c)
        q=fmpq_mat([[v.get(m,0)] for m in holes]);coeff=R*q;proj=A*coeff
        assert A.transpose()*(proj-q)==fmpq_mat(7,1)
        for ii,m in enumerate(holes):
            if proj[ii,0]:y[m+(h<<8)]=Q(str(proj[ii,0]))
        for i in range(7):
            if coeff[i,0]:z.append([i,h<<8,str(coeff[i,0])])
    assert z and y
    row=dict(y=[[k,str(c)] for k,c in sorted(y.items())],z=z)
    paths=[Path(__file__),W/'A0010_3210_row.py',W/'B7_small_velocity.py',W/'B6_ordinary_check.py',W/'B6_split_to_unit.py']
    doc=dict(slot_order='raised k1, k3, k2, k0; unit octonion frame. k0 high contributes its full word only.',minimal_input='A0010_3210_row.cseed(), with its printed signs and no extra row-factor',
        raw_attachments=len(raw),direct_checks=[len(coords),5],rows=[row],inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in paths})
    out=W/'B7-3210-small.json';out.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('3210 raised k1',len(y),len(z),len(raw),sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
