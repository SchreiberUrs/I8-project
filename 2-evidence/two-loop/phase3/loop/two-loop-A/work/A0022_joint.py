"""Fully coupled multi-Cartan word count at leading tariff frontiers of all complete product classes."""
from collections import Counter
from pathlib import Path
from time import perf_counter
import json,sys
from A0022_flow import batch,word
from A0022_price import axes_key
from A0019_primitive_price import load
from B19_mergers import separate
from A0013_angular_transfer import controls
def key_and_native(k,chart,weights):
    w=separate(k,chart);data=axes_key(w,weights)
    return (k,data),[list(x) for sp in data for x in sp]
def main():
    controls();st=perf_counter();source=sys.argv[1];lo,hi=map(int,sys.argv[2:4]);tiers=sys.argv[4:] or ['mixed','form']
    chosen={};ref=load('A0022-'+source)
    for rank,chart,candidates in ref['run_candidate_sets']:
        if chart not in tiers or rank==7:continue
        for i,k,price,weights in candidates[lo:hi]:
            tag,labels=key_and_native(k,chart,weights)
            chosen[tag]=labels
    inp=[(k,list(map(list,zip(*v))),'ward',True,0) for (k,key),v in chosen.items()]
    data=batch(inp);out=[[k,labels,r] for ((k,key),labels),r in zip(chosen.items(),data)]
    print(json.dumps(dict(source=source,frontier=[lo,hi],charts=tiers,entries=out,cases=len(out),by_species=dict(Counter(k for k,z,r in out)),seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
