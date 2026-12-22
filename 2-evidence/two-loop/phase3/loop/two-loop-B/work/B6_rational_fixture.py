"""Check the rational 5D pair root and a full six-body read against its modular receipt."""
from B6_exact_pull import evaluate,af,FLAGS,cut,XI,J,W
from A0010_modjet import red,P
from flint import fmpq
import json,sys
def main(j=3,i=0,th=1,fi=0):
    src=json.loads((W/f'B6-3321-full-flag{fi}.json').read_bytes())
    slot=src['values'][f'{j}/{th}/{i}'];direct=slot['dir']
    v=evaluate(j,i,th,fi,direct)
    def residue(x):return int(x.p)%P*pow(int(x.q)%P,-1,P)%P
    assert [[[residue(x) for x in col] for col in row] for row in v]==slot['v']
    vals=[[[str(x) for x in col] for col in row] for row in v]
    out=dict(key=[j,i,th,fi],direction=direct,values=vals)
    (W/f'B6-rational-check-{j}-{i}-{th}-{fi}.json').write_text(json.dumps(out,indent=1)+'\n')
    print('replayed Q entry',out)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
