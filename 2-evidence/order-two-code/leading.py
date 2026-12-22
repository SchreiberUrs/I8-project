"""Physical component reads in the indicated coframe and magnetic-current charts."""
from fractions import Fraction as F
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'spinor_flux'))
from spectral_bottom import run,blocks,coeff_reader
sys.path.insert(0,str(here/'magnetic_flux'))
from read_flux_contact import evaluate
def main():
    data=json.loads((here/'spinor_flux/k16-input.json').read_text())
    flux={tuple(i):F(x) for i,x in data['lower_flux']}
    term,block=run(flux,[data['coframe']],data['spin'])
    source=coeff_reader(blocks(flux,F(1,6)))((0,)*6+(31,)*2)
    assert source==F(16,81)
    seven_imag=F(term)/512
    assert seven_imag==F(17,69984)
    print('X08 monomial:',source/4096,'range projection of G7(1,6):',seven_imag,'i',block)
    data=json.loads((here/'magnetic_flux/three-flux-input.json').read_text())
    for order in [1,2]:
        data['order']=order
        result=evaluate(data)
        expected=('-32','-8') if order==1 else ('768/5','192/5')
        entries={tuple(row[:-1]):row[-1] for row in result['H7']}
        assert entries==dict(zip(((0,1,3,4,5,9,10),(1,2,3,4,5,9,10)),expected))
        print('pure-flux body',order,result)
if __name__=='__main__':main()
