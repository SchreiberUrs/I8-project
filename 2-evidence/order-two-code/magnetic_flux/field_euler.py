"""The local field Euler family of a supplied component density in one probe evaluation."""
from component_laws import *
from local_spin_jets import Extension
from local_noether import parameter_euler
from raw_jet_ring import coordinates
def local_euler(W,h,C,psi,density,which=('frame','C','psi')):
    result={'frame':{},'C':{},'psi':{}}
    keys=list(coordinates());table={i:(k,coord) for k,coord,i in keys}
    for odd in (False,True):
        use=[(k,coord,i) for k,coord,i in keys if k in which and (k=='psi')==odd]
        if not use:continue
        ext=Extension(W,odd);V=ext.W
        arrays=dict(zip(('frame','C','psi'),(ext.tensor(h),ext.tensor(C),ext.tensor(psi))))
        for k,coord,i in use:
            probe=V.key(1,0,((0,i,()),))
            arrays[k][coord]=add(arrays[k].get(coord,{}),{probe:Q(1)})
        raw=ext.strip(density(V,arrays['frame'],arrays['C'],arrays['psi']))
        e,_=parameter_euler(W,raw)
        for i,v in e.items():
            k,coord=table[i];result[k][coord]=v
    return tuple(result[k] for k in ('frame','C','psi'))
