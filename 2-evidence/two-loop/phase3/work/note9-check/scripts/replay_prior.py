import os
import sys
sys.path.insert(0,os.environ.get('N9_BWORK','<private-archive>/n9/bwork'))
which=sys.argv[1]
if which=='400':
    import B5_fourspan_mixed as M; print('400', M.run((4,0,0),12,0,'verify'),flush=True)
elif which=='220':
    import B5_fourspan_mixed_jet as J; print('220', J.run('220',12,0,6),flush=True)
elif which in ('110','310'):
    import B5_fourspan_angular_jet_fixed as D; nu=tuple(map(int,which)); N=4 if which=='110' else 12
    print(which, D.run(nu,N,0),flush=True)
