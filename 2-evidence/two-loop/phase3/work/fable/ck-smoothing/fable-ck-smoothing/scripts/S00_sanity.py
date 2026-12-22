import numpy as np, json, sys
from cliff11 import *
rng = np.random.default_rng(20261121)
out = {}
# Clifford + C
err = max(np.linalg.norm(GAM[a]@GAM[b]+GAM[b]@GAM[a]-2*(a==b)*np.eye(32)) for a in range(11) for b in range(11))
out["clifford_err"] = err
out["C_antisym_err"] = float(np.linalg.norm(C + C.T))
out["C_unitary_err"] = float(np.linalg.norm(C @ C.conj().T - np.eye(32)))
out["Cgam_sym_err"] = float(max(np.linalg.norm(m - m.T) for m in CG))
out["Cgam2_sym_err"] = float(max(np.linalg.norm(m - m.T) for m in CGG.values()))
# Fock states
e0, e31 = fock(0), fock(31)
out["e0_pure"] = float(np.linalg.norm(vec(e0))); out["e0_two"] = float(np.linalg.norm(two(e0)))
out["e31_pure"] = float(np.linalg.norm(vec(e31)))
out["cc_e0_is_e31_overlap"] = float(abs(np.vdot(e31, cc(e0))))
# rank of gam_a lam at Cartan e0 and at generic pure
lam = random_pure(rng)
out["generic_pure_resid"] = float(np.linalg.norm(vec(lam)))
out["rank_gen"] = int(np.linalg.matrix_rank(Ngen(lam), tol=1e-8))
out["rank_cartan"] = int(np.linalg.matrix_rank(Ngen(e0), tol=1e-8))
N = two(lam)
out["rank_N_generic"] = int(np.linalg.matrix_rank(N, tol=1e-8))
out["N_null_NN"] = float(abs(np.sum(N*N)))
out["dim_tangent_generic"] = int(tangent_basis(lam)[0].shape[1])
out["dim_zariski_tangent_cartan"] = int(tangent_basis(e0)[0].shape[1])
# conjugate is pure
out["cc_pure"] = float(np.linalg.norm(vec(cc(lam))))
out["pairing_is_hermitian"] = float(abs(br(lam, cc(lam)) - np.vdot(lam, lam)))
# which e0 + e_k are pure non-Cartan lines through e0
good = []
for k in range(1, 32):
    l = e0 + fock(k)
    if np.linalg.norm(vec(l)) < 1e-12 and np.linalg.norm(two(l)) > 1e-12:
        good.append(k)
out["pure_noncartan_e0_plus_ek"] = good
print(json.dumps(out, indent=1))
