"""Search an explicit alternating weight-fifteen residual-spin-two contact."""
from itertools import combinations,permutations
import json,numpy as np
import five_angular_frames as F
from geometric_flag_basis import root
P=np.array(list(permutations(range(6))),dtype=np.int64);sg=np.array([F.H.parity(u) for u in P])
def value(arr,tab):
    T,C,s=arr
    return (sg*T[tuple(P[:,tab[0]].T)]*C[tuple(P[:,tab[1]].T)]*s[tuple(P[:,tab[2]].T)]).sum()
def main():
    p=1009;rng=np.random.default_rng(77);frames=[]
    for i in range(210,250):
        try:
            u=F.init(i,p);L,R=F.at(u,0,p);z=F.isotropic(2*i,p)
        except (AssertionError,ValueError):continue
        frames.append((i,F.generator_data(L,R,z,p)))
        if len(frames)==3:break
    pairs=list(combinations(range(6),2));A=(0,1,2)
    for ab in pairs:
        for cd in pairs:
            if set(ab)&set(cd):continue
            for pair in pairs:
                t=[A,ab+cd,pair];vals=[int(value(arr,t)%p) for _,arr in frames]
                if any(vals):
                    print('contact',t,'values',vals,flush=True)
                    (root/'five-odd-contact.json').write_text(json.dumps(dict(table=t,prime=p,frames=[i for i,_ in frames],values=vals),indent=1))
                    return
    print('all two-Pfaffian connected-insertion scalar columns vanish')
if __name__=='__main__':main()
