"""Euler and target sizes for the three-hole common first-height space."""
from B9_positive_jet_space import *
def box(s):
    return [tuple(v+(i==j) for j,v in enumerate(s)) for i in range(4) if not i or s[i]<s[i-1]]
@cache
def multiplicity(m,k,s):
    r=count(m,k,min(s),highest=s)
    return r[0]['virtual'],r[1]['virtual']
def tilt(m,k,s):
    return multiplicity(m,k,s)[1]-sum(multiplicity(m,k,t)[0] for t in box(s))
def hard_complex(m,k,q):
    return [sum(tilt(m,k-i,(q+i-j,q+i-j,q+j,q+j)) for j in range(i//2+1)) for i in range(k+1)]
def main():
    m=10;k=3;q=5
    hard=hard_complex(m,k,q)
    shear=[tilt(m,1,(6,6,6,5))]
    # Tensor the shear output det^6 times L* by the skew two-vector.
    # S_(1,1) times S_(1,1,1) by vertical Pieri, then shift by det^5.
    shapes=set()
    s=(6,6,6,5)
    for a,b in combinations(range(4),2):
        z=tuple(x+(i in (a,b)) for i,x in enumerate(s))
        if list(z)==sorted(z,reverse=True):shapes.add(z)
    shear.append(sum(tilt(m,0,t) for t in shapes))
    cubic=tilt(m,0,(6,6,6,6))
    print('hard',hard,'Euler',sum((-1)**i*v for i,v in enumerate(hard)),'shear',shear,'cubic',cubic,flush=True)
    f=W/'B9-higher-char.json';f.write_text(json.dumps(dict(hard=hard,shear=shear,cubic=cubic,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9_positive_jet_space.py')}),separators=(',',':'))+'\n')
    print(sha256(f.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
