"""Check modular nonforward limits of full physical tree products against routed box cuts."""
from fractions import Fraction as F
from itertools import permutations,product
from math import prod
from pathlib import Path
import hashlib,json,random,sys
from recoil_supergravity import guts,trees,MHV
from exceptional_tree_forest import sample
from three_cut_susy import BOX,klt,mat,add,sq,neg,det
def box(a,fixture=sample):
    left,right=fixture(4,a,F(0));ext=left[:a]+right[:4-a];cc=left[a:]
    G=json.loads(BOX.read_bytes())
    ch=[sq(add(mat(ext[i]),mat(ext[j]))) for i,j in ((0,1),(1,2),(0,2))]
    out=F(0);cnt=0
    for rec in G['graphs']:
        for flip in range(2):
            arms=[arm[::-1] if flip else arm for arm in rec['paths']]
            for D in product(*(range(len(h)+1) for h in arms)):
                if {i for ar,b in zip(arms,D) for i in ar[:b]}!=set(range(1,1+a)):continue
                for cuts in permutations(cc):
                    d=1
                    for v,ar,b in zip(cuts,arms,D):
                        for k,seq in ((mat(v),ar[:b][::-1]),(mat(neg(v)),ar[b:])):
                            for i in seq:
                                k=add(k,mat(ext[i-1]));d*=sq(k)
                    out+=F(ch[rec['channel']]**2,d);cnt+=1
    scalar=prod(ch)*klt(ext,0)*det(ext[0][0],ext[1][0])**8
    return scalar*out,cnt

def run():
    for a in (0,1):
        b,n=box(a)
        for p in (65521,65537):
            target=b.numerator*pow(b.denominator,-1,p)%p
            seq=[]
            for seed in (3,7,11,13,17,23):
                L,R=sample(4,a,F(p));perm=list(range(len(R)));random.Random(seed).shuffle(perm)
                try:t,m=guts(4,a,F(p),perm)
                except (ZeroDivisionError,ArithmeticError,TypeError):continue
                v=t.numerator*pow(t.denominator,-1,p)%p if t.denominator%p else None
                seq.append((seed,v,m))
            print(a,p,n,target,seq,'ratio',[(v*pow(target,-1,p)%p if v is not None else None) for _,v,_ in seq])
if __name__=='__main__':run()
