"""Exact labelled Ward groups in other four-soft grading sectors, K=6, minimal w."""
import os,sys,subprocess
from pathlib import Path
cases=['mid,mid,mid,zero','large,small,small,small','large,mid,small,zero','large,large,zero,zero']
def case():
    from B5_soft_tate_rational import output,configs,multiplicity,weightlist,check_raw,K
    check_raw()
    dims=[sum(multiplicity(d,a) for d in configs(g) for a in weightlist[g]) for g in (1,2,3)]
    r=[output(i).rank() if dims[i-1] else 0 for i in (1,2)]
    print('LEGS',K,'cochains',dims,'ranks',r,'H',dims[1]-sum(r),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:case()
    else:
        for k in cases:
            e=os.environ.copy();e['I8_TATE_LEGS']=k
            subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),k],check=True,env=e)
