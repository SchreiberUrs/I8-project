"""Rank-screen the affordable whole-grade menus before requesting costly modular certificates."""
from collections import Counter
from time import process_time
import json
from all_ward_menus import COST,read,BothMenus,shapes,costs,check_stop
from priced_grade_search import floor,dimension
from partial_angular_caps import AngularCaps
def main():
    st=process_time();m=BothMenus();z=read(COST/'joint-ward-profiles.json');nine,root=costs(m,z['effective_prices'])
    cc=read(COST/'all-menus-joint-ward-profiles.json')['rows'];records=[]
    # Evaluate at actual thresholds, recording new tests necessary beyond the frozen catalog.
    for w,r in ((2,3),(4,3),(6,3),(2,4),(4,4),(6,4),(2,5),(4,5),(2,6)):
        check_stop();row=next(a for a in cc if a['w']==w and a['r']==r)
        sh=shapes(w);seq={s:sorted((p[r-3],h) for (q,h),p in a.items() if q==w) for s,a in (('nine',nine),('root',root))}
        floors=[(s,min((floor(seq[t],s,t),t) for t in seq)) for s in sh]
        cut=sorted({f for s,(f,t) in floors});offers=[]
        for rate in cut:
            passed=[(s,t) for s,(f,t) in floors if f<=rate]
            missing=[s for s,(f,t) in floors if f>rate]
            required=[s for s,t in passed if row['by_shape'][','.join(map(str,s))][0]>rate]
            if not required:continue
            offers.append(dict(price=rate,could_cover=len(passed),missing=missing,needs=required,
                max_test_dimension=max(map(dimension,required)),dimension_sum=sum(map(dimension,required))))
        for h in (0,1,3,6,10):
            bins=[q for q in offers if len(q['missing'])<=h]
            if bins:
                q=bins[0];print(w,r,'missing<=',h,'price',round(q['price']),'need',len(q['needs']),'maxdim',q['max_test_dimension'],flush=True)
        records.append(dict(w=w,r=r,whole=row['mixed'],floors=[[s,f,t] for s,(f,t) in floors],offers=offers))
    check_stop();(COST/'joint-grade-frontiers.json').write_text(json.dumps(dict(rows=records,cpu_s=process_time()-st),separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
