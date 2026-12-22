"""Combined dressed graph words at every single normal weight required by the tilted readings."""
from time import perf_counter
import json
from A0022_flow import batch
from A0019_primitive_price import load
from A0013_angular_transfer import controls

def main():
    controls(); t=perf_counter()
    base={(k,tuple(w)):v for k,w,v in load('A0022-compiled-all')['rows']}
    bare={(k,tuple(w)):v for k,w,v in load('A0022-weight-trees-1')['normal_bare']}
    new=sorted(set(bare)-set(base))
    vals=batch([(k,[w],'dressed',True,0) for k,w in new])
    all_counts=dict(base);all_counts.update(zip(new,vals))
    for key,old in bare.items():
        assert all(x<=y for x,y in zip(old,all_counts[key]))
    print(json.dumps(dict(rows=[[k,w,v] for (k,w),v in zip(new,vals)],additional=len(new),covered=len(all_counts),seconds=perf_counter()-t),separators=(',',':')))

if __name__=='__main__':main()
