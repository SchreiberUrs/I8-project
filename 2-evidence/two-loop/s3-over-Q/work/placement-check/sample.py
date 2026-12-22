import itertools,json,random,sys
from pathlib import Path
from independent import ROOT,SHAPES,canonical,exchange,jac
from functools import lru_cache
sys.path.insert(0,str(ROOT/"frozen"))
import i8theta

@lru_cache(None)
def valid(sorted_paths):
    return jac(sorted_paths)!=0

def draw():
    rng=random.Random(82913061)
    sample=[]
    for si,shape in enumerate(SHAPES):
        found=set()
        while len(found)<40:
            seq=rng.sample(range(10),10);a,b=shape[0]-1,sum(shape[:2])-2
            pl=canonical((seq[:a],seq[a:b],seq[b:]))
            if valid(tuple(tuple(sorted(t)) for t in pl)) and pl not in found:
                found.add(pl);sample.append(dict(si=si,place=pl,kind="random"))
    # Both ends of an exchange which requires changing the displayed representative.
    witness=((0,2),(8,1,4,5),(9,3,6,7))
    for pl in (witness,canonical(exchange(witness))):
        assert canonical(pl)==pl and canonical(exchange(pl))!=exchange(pl) and jac(pl)!=0
        if not any(t['si']==3 and t['place']==pl for t in sample):
            sample.append(dict(si=3,place=pl,kind="targeted"))
    return sample

if __name__=="__main__":
    data=ROOT.parent/"s3-run-p2"/"results"/"units"
    files=sorted(data.glob("s3_*_*_*.npz"))
    registered=set(i8theta.units())
    assert len(files)==len(registered)==6720
    picks=random.Random(82913062).sample(files,3)
    units=[]
    for f in picks:
        u=tuple(map(int,f.stem.split("_")[1:]));assert u in registered
        places=list(i8theta.placements(*u))
        units.append(dict(file=f.name,unit=u,places=places))
    sample=draw()
    (ROOT/"sample.json").write_text(json.dumps(dict(placements=sample,units=units),separators=(",",":"))+"\n")
    print(len(sample),[(u["file"],len(u["places"])) for u in units],flush=True)

