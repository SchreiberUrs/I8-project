"""Exact checks of the Clifford forms of the 4-form operators used by the fast evaluator (d4_fast.py):
 Gamma(Pi(p) w) = (1/2)(p^2 Gamma(w) - pslash Gamma(w) pslash),  Pi(p) = P P^T = (p wedge)(p contract) on 4-forms;
 Gamma(V w) = (1/2) sum_ab H_ab Gamma^a Gamma(w) Gamma^b,    V = (1/2) trH - Hder (C-line insertion);
 Gamma(Vt w) = (1/4) trH Gamma(w) + (1/4) sum_ab H_ab Gamma^a Gamma(w) Gamma^b,  Vt = (1/2) trH - (1/2) Hder (Pauli-H vertex);
 F4(Y) = sum_B Gamma^B Y Gamma^B is diagonal on Clifford ranks."""
import numpy as np, json, hashlib
from d4_rules import GC, DIM, G4, Pnu, Hder4, F4
rng = np.random.default_rng(5)
out = {}
p = rng.integers(-3, 4, DIM); P = np.einsum('n,nAc->Ac', p, Pnu); Pi = P @ P.T
ps = sum(p[a]*GC[a] for a in range(DIM))
lhs = np.einsum('AB,Aij->Bij', Pi, G4)                       # Gamma(Pi e_B) = sum_A Gamma^A Pi_{AB}
rhs = 0.5*((p @ p)*G4 - np.matmul(np.matmul(ps, G4), ps))
out['Pi'] = bool(np.allclose(lhs, rhs))
R = rng.integers(-2, 3, (DIM, DIM)); H = R + R.T
Vm = 0.5*np.trace(H)*np.eye(len(F4)) - Hder4(H)
lhs = np.einsum('AB,Aij->Bij', Vm, G4)
rhs = 0.5*sum(H[a, b]*np.matmul(np.matmul(GC[a], G4), GC[b]) for a in range(DIM) for b in range(DIM) if H[a, b])
out['V'] = bool(np.allclose(lhs, rhs)); out['V_symmetric'] = bool(np.array_equal(Vm, Vm.T))
Vt = 0.5*np.trace(H)*np.eye(len(F4)) - 0.5*Hder4(H)
lhs = np.einsum('AB,Aij->Bij', Vt, G4)
rhs = 0.25*np.trace(H)*G4 + 0.25*sum(H[a, b]*np.matmul(np.matmul(GC[a], G4), GC[b]) for a in range(DIM) for b in range(DIM) if H[a, b])
out['Vt'] = bool(np.allclose(lhs, rhs))
print(out); assert all(out.values())
canon = json.dumps(out, sort_keys=True); open('d4_cliff_check.out', 'w').write(canon + '\n')
print('result sha256:', hashlib.sha256(canon.encode()).hexdigest())
