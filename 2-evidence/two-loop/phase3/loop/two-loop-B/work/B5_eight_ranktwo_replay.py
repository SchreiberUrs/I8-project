"""Exact character, endpoint, and normal-socle checks for the next-valence target."""
from math import prod,factorial
from collections import Counter
from B4_seven_label_bound import partitions,schur_trace
from B5_eight_ranktwo_endpoint import run
from B5_rank2_stabilizer import bott_constants
def main():
    out=run()
    assert [(t,v) for t,v,n in out if n]==[(2,{(2,2,1,1):1})] and sum(n for t,v,n in out)==45
    for e,w in [(9,(1,0,0)),(10,(0,0,0))]:
        assert e-5+6 not in bott_constants(w) and (e-5)%3
    partition=(10,10,2,2,1,1)
    rows=[]
    for c in partitions(8):
        n=factorial(8)//prod(i**a*factorial(a) for i,a in Counter(c).items())
        rows.append((c,n,schur_trace(partition,c),(-1)**(8-len(c))))
    ans=sum(n*a*s for _,n,a,s in rows)
    assert ans==877*factorial(8) and rows[-1][2]==35135100
    print('S8 Bose scalar sections',ans//factorial(8),'identity trace',rows[-1][2],flush=True)
if __name__=='__main__':main()
