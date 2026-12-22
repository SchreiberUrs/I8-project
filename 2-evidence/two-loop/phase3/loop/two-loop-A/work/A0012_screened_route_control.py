"""Remove boost restrictions from the coloured-word route implementation and
compare every answer with the independent histogram and Burnside recurrences."""
import A0012_screened_denominators as mod
from A0012_top_boost_routes import reg
from pathlib import Path
from functools import cache
import json
@cache
def endpoint(k,d,tag,sl,right):return int(reg(k,d,tag))
@cache
def mapping(s,b,ax,d,tag,sl):return ((0,1),) if reg((s,b),d,tag) else ()
def main():
    mod.endpoint=endpoint;mod.mapping=mapping
    ref=json.loads((Path(__file__).parent/'A0012-onepoint-denominators.json').read_bytes())['data'];checks=0
    for tag,typ in [('C','0,10,0'),('H','1,9,0')]:
        for e in (12,13):
            x=mod.solve(tag,e);y=ref[typ][str(e)]
            for a,b in [('generic','generic'),('one_fixed_pair','fixed_by_one_individual_twin_swap'),('actual','actual')]:
                assert x[a]==y[b],(tag,e,a,x[a],y[b]);checks+=len(x[a])
    print(json.dumps({'integer_checks':checks,'sectors':4}))
if __name__=='__main__':main()
