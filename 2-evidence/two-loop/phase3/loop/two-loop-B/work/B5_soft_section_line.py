"""Find a Bose section with at least two occurrences of every label in each monomial."""
from collections import Counter
from itertools import combinations_with_replacement
import random
import numpy as np
from B5_merge_certificate import A,P

def run():
    x,y=A.tabs(A.frames(7,4,4,7542))
    rng=random.Random(931774)
    for it in range(40000):
        e=sorted(rng.choices(range(21),k=7))
        deg=Counter(i for j in e for i in A.p2[j]);deg.update(A.p4[0])
        if min(deg[i] for i in range(7))<2:continue
        v=A.word(0,e,x,y)
        if np.any(v):
            print('trial',it,'four-minor',A.p4[0],'brackets',[A.p2[j] for j in e],'label degrees',[deg[i] for i in range(7)],'values',v.tolist(),flush=True)
            return 0,e
    raise AssertionError('no witness')
if __name__=='__main__':run()
