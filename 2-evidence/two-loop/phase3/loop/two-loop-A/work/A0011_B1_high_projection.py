"""The linear little-spin coefficient uses only the odd part of a polynomial of degree at most four."""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
import json
W=Path(__file__).resolve().parent
P=65537
def main():
    assert not any((w/f).exists() for w in (W.parent,W.parent.parent) for f in ('STOP','PAUSE'))
    p=W/'A0011-higher-3321-k1-B1-y-mark4.json';d=json.loads(p.read_bytes())['values']
    ts=(1,-1,2,-2);rows={};inputs={}
    for t in ts:
        for i in (0,1,2,3,5,6):
            k=f'{t}/{i}';inputs[k]=d[k]
        for s in range(2):
            v=[0]*10
            for i in (0,1,2,3,5,6):
                cs=d[f'{t}/{i}']['spins'][s];q=sum(map(Q,cs['inner']))
                v=[(a+b)%P for a,b in zip(v,cs['contact']+[q.numerator*pow(q.denominator,-1,P)])]
            rows[t,s]=v
    v=[[((8*(a-b)-(c-d))*pow(12,-1,P))%P for a,b,c,d in zip(*[rows[t,s] for t in ts])] for s in range(2)]
    # This full interpolation identity accommodates every even coefficient
    # as well as the cubic odd term; the spin-four quartic cancels exactly.
    for k in range(5):assert Q(8*(1**k-(-1)**k)-(2**k-(-2)**k),12)==int(k==1)
    joint=[(a+b)%P for a,b in zip(*v)]
    entire=json.loads(p.read_bytes()).get('projected')
    if entire:assert joint==entire
    return dict(prime=P,mark=4,family='3321 B1, longitudinal only',spin3_spin4=v,joint=joint,closed_roots=inputs,
      hashes={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),W/'A0011_y_B1.py',W/'A0011-higher-3321-k1-B1-y-mark6.json')})
if __name__=='__main__':print(json.dumps(main(),separators=(',',':')))
