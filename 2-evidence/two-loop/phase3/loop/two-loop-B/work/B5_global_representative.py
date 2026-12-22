"""Serialize the rational sextic seed specifying a global seven-field rigid witness."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
import json
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
SOURCE=ROOT/'work'/'two-loop'/'chi9-seven'/'SEXTIC-HOMOGENEOUS-KERNEL.json'
def run():
    data=json.loads(SOURCE.read_bytes())
    pa=json.loads((SOURCE.parent/'SEXTIC-PARITY.json').read_bytes())
    rr=json.loads((SOURCE.parent/'HOMOGENEOUS-SEXTIC-READS.json').read_bytes())
    assert pa['even_dimension']==rr['physical_sample_rank']==8 and pa['odd_dimension']==0
    assert [[Fraction(x) for x in row] for row in pa['parity_matrix']]==[[int(i==j) for j in range(8)] for i in range(8)]
    assert 'Gram-extension' in (SOURCE.parent/'LOWER-CHOICES.md').read_text(encoding='utf-8')
    w=list(map(Fraction,data['kernel'][1]))
    assert len(w)==139 and len(data['kernel'])==8
    ids=[(i,str(a)) for i,a in enumerate(w) if a];assert len(ids)==38 and ids[-1]==(106,'1')
    obj=dict(convention='zero-based archived CHI9-SEVEN sextic coordinates; vanishing entries omitted',
             coordinates=139,nonzero_coefficients=ids,source_file=str(SOURCE),sha256=sha256(SOURCE.read_bytes()).hexdigest(),
             lower_cochain='H is the compatible stationary lift of h1 with other new lower choices zero.',
             seven_field_representative='Z7 = (D H)_7; stationary choices differing by D0 at seven give the same rigid class.',
             eight_field_extension='Z8 = (D H)_8; D0 Z8 + D1 Z7 = 0.',
             normalized_minimal_3330_read=-1512,homogeneous_sextic_GGG_precursor=-72,
             scope='Class modulo regular D0 boundaries. It is itself a compatible lower transport.')
    p=HERE/'B5-global-rigid-witness.json'
    if p.exists():assert json.loads(p.read_bytes())==json.loads(json.dumps(obj))
    else:p.write_text(json.dumps(obj,indent=2)+'\n')
    print('global representative: 38/139 rational sextic coefficients; final nonzero global coordinate 106, coefficient 1')
if __name__=='__main__':run()


