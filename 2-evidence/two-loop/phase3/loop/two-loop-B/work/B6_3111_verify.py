"""Verify sampled ordinary 3111 coefficients by literal graded connection and charge."""
from B6_ordinary_check import literal
from B6_split_to_unit import read3111,check_star
from B6_frame_control import main as frame
from B6_ordinary3111 import W,np
from random import Random
from hashlib import sha256
import json
def main():
    check_star();frame();rr=read3111();rng=Random(613111);rec=[]
    for j,z in enumerate(rr):
        tab={};probes=[]
        for c in range(6):
            a=np.load(W/f'B6-3111-r{j}-c{c}.npy');d={int(k):int(v) for k,v in a}
            assert not tab.keys()&d.keys()
            tab.update(d);probes.extend(rng.sample(list(d),min(6,len(d))))
        for k in probes:assert literal(k,z,(2,6,2,2))==tab[k],(j,k)
        rec.append(len(probes))
    out=dict(ordinary_monomial_checks=rec,split_sha256=sha256((W/'B6-3111-split.json').read_bytes()).hexdigest(),coherent_sha256=sha256((W/'B6-3111-coherent.json').read_bytes()).hexdigest())
    (W/'B6-3111-ordinary-check.json').write_text(json.dumps(out,indent=1)+'\n');print(out)
if __name__=='__main__':main()
