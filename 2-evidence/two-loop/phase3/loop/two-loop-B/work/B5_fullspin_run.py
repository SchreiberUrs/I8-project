"""Use both Spin(7) isotypic exclusions and the linear broken generator on all weights."""
import sys
import B5_fourspan_cluster as C
import B5_fourspan_fullspin as S
M=C.M
def run(s,n,k,verify=False):
    nu=tuple(map(int,s));M.L.E.higher=S.full
    M.wtset=C.weights([nu])
    return M.run(nu,n,k,'verify' if verify else 'full','B5-4D-spin7-')
if __name__=='__main__':
    for spec in sys.argv[1:]:
        s,n,k=spec.split(':');print(run(s,int(n),int(k)),flush=True)

