"""Projected rank-five triangle periods for the mixed Rarita, metric and form path."""
import argparse
from B21_common import controls
from B21_even_two import AXES
from B21_three_form_periods import pattern,main
from B21_three_periods import DUAL

def odd_data():
    dest=[]
    for a,A in enumerate(AXES):
        controls()
        for b in range(12):
            p=[(i,0) for i in A]+([(DUAL[b],2)] if b<11 else [])
            for c in range(11):
                q=p+[(DUAL[c],0)]
                for d in range(11):
                    slots=tuple(sorted(q+[(d,1)]))
                    axes=[i for i,s in slots]
                    if axes.count(4)-axes.count(9)!=2 or axes.count(2)!=axes.count(7):continue
                    value=pattern(slots)
                    if value:dest.append((((a*12+b)*11+c)*11+d,value))
    return dest

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify,odd=True)

