"""Durable sparse directions of the actual cyclic fibre and its pairing.

The list of coordinate pivot labels alone is not an isotropic fibre.
Each vector below is expressed in the named CJS BV coordinates.
"""
from time import process_time
import numpy as np
from cjs_aux import AX,PAIRS,TRIPLES,pivots,names,write_result
from fibre_determinant import Fiber

def sparse(matrix):
    return [[[int(i),int(column[i])] for i in np.flatnonzero(column)] for column in matrix.T]

def main():
    tick=process_time()
    f=Fiber();n=names()
    data={"index_base":0,"N.B.":"X and Y are image-space vectors. Each pivot chooses a generator, not a coordinate-axis polarization.",
          "X_coordinates":n["odd_inputs"],"Y_covector_coordinates":n["even_targets"],
          "X_columns":sparse(f.x),"Y_columns":sparse(f.y),
          "U_spin_masks":list(map(int,f.u)),"V_coordinate_covectors":[n["ghost_targets"][i] for i in f.v],
          "H_covector_coordinates":[s.replace("psi","Kpsi") for s in n["odd_inputs"][55:]],
          "H_columns":sparse(f.h),
          "pairing_matrix_convention":"Column-encoded M=Y^t C X, N=B[V,U], T=H^t E H. Use Y M^{-t}, V N^{-t} for pivot-normalized partner rows. E is in scaled units.",
          "M_columns":sparse(f.blocks[0]),"N_columns":sparse(f.blocks[1]),"T_columns":sparse(f.blocks[2]),
          "base_indexed_blocks":[list(m.shape) for m in f.blocks],"cpu_seconds":process_time()-tick}
    write_result("cyclic-fibre.json",data)
    print(data["base_indexed_blocks"],f.x.shape,f.y.shape,f.h.shape)
if __name__=="__main__":
    main()
