"""Independent canonical graph enumeration for the constrained ghost-pair cycle indices."""
from collections import Counter
from itertools import product
from time import process_time
from unittest.mock import patch
import json
from passive_ghost_prices import orbit_count,read,COST,check_stop
import clebsch_colored_brute as literal

def main():
    check_stop();st=process_time();idx=read(COST/'passive-ghost-indices.json')['tables'];results=[];original=literal.allpaths
    for colors,graph in [('nn',set()),('nm',set()),('nm',{'mn'}),('nnm',{'mn'}),('nmp',{'mn','mp'})]:
        order=tuple(sorted(set(colors)));m=tuple(colors.count(c) for c in order)
        def allowed(a,b):return ''.join(sorted((a,b))) in graph
        adj=tuple(sum(1<<j for j,b in enumerate(order) if allowed(a,b)) for a in order)
        def paths(kind,marks,hard):
            if kind=='F':
                for x,y in zip(marks,marks[1:]):
                    if len(x)==len(y)==1 and x in order and y in order and not allowed(x,y):return ()
            return original(kind,marks,hard)
        for h,pen in product(range(3),range(2)):
            tag=f'{len(colors)},{h},{pen}'
            if tag not in idx:continue
            hard='C'*(2-h)+'H'*h
            with patch.object(literal,'allpaths',paths):actual=literal.brute(colors,hard,pen,'F')
            t=idx[tag]['filtered'];v=sum(cnt*orbit_count(tuple(f),tuple(p),m,adj) for f,p,cnt in t)
            assert v%24==0 and v//24==actual,(tag,colors,graph,actual,v)
            results.append([colors,sorted(graph),h,pen,actual])
    check_stop();(COST/'passive-ghost-literal.json').write_text(json.dumps(dict(rows=results,cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
    print('literal canonical orbit comparisons',len(results),'CPU',process_time()-st,flush=True)
if __name__=='__main__':main()
