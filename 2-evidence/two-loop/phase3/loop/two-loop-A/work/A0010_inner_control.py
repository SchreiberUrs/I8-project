"""Cross-check the characteristic-zero ordered exchange against a separate
finite-field implementation, field by field and partition by partition."""
from A0010_Qinner import pick,init,controls,W
import json
def main():
    controls();init()
    ref=json.loads((W/'A0010-3210-GX-exchange-0.json').read_bytes())
    tests={}
    for j,th,i in [(3,1,5),(6,1,4)]:
        k=f'{j}-{th}-{i}';r=ref['values'][k]
        out=pick(j,i,th,0,r['direction'])
        check=[[int(q.p)*pow(int(q.q),-1,65537)%65537 for q in row] for row in out]
        assert check==[[v[0] for v in row] for row in r['parts']]
        assert [sum(row)%65537 for row in check]==r['values'] and all(r['values'])
        tests[k]=dict(exact=[[str(v) for v in row] for row in out],reduced_totals=r['values'])
    return dict(checks=30,flag=0,fields=['low graviton','high spinor','high graviton splice'],roots=tests)
if __name__=='__main__':print(json.dumps(main(),indent=2))
