"""Coherent 3210 rank-test probes in all five residual Fock sectors."""
from A0010_3210_normal import *
from pathlib import Path
def full(r,j,n):
    raw=apply(r,j,n,'raise');ks=np.fromiter(raw,dtype=np.int64);vs=np.fromiter(raw.values(),dtype=np.int64);pc=np.array([k.bit_count() for k in range(256)])
    parts=np.stack([(ks>>(8*f))&255 for f in range(4)]);sizes=pc[parts]
    assert np.all(sizes==sizes[0]),'the Spin6 Weyl weights of the four species must agree'
    parts.sort(axis=0);keys=sum(parts[f]<<(8*f) for f in range(4));out={}
    for b in range(5):
        q=sizes[0]==b+2;k=keys[q];v=vs[q]
        if not len(k):out[str(b)]=[];continue
        ix=np.argsort(k);k=k[ix];v=v[ix];u,ind=np.unique(k,return_index=True)
        zz=np.add.reduceat(v,ind)%P;out[str(b)]=[[int(x),int(y)] for x,y in zip(u,zz) if y]
    return out
def main():
    controls();r=row();cs={}
    for j,n in enumerate((5,3,1),1):cs['psi'+str(j)]=full(r[j],j,n)
    bot=r[4]
    for j,n in enumerate((6,4,2),1):cs['grav'+str(j)]=full(bot,j,n);bot=apply(bot,j,n,'physical')
    assert not bot
    old=json.loads((Path(__file__).parent/'A0010-3210-normal.json').read_bytes())
    assert all(s['2']==old['contractions'][k] for k,s in cs.items())
    return dict(prime=P,contractions=cs,support={k:[len(c[str(i)]) for i in range(5)] for k,c in cs.items()})
if __name__=='__main__':print(json.dumps(main(),separators=(',',':')))
