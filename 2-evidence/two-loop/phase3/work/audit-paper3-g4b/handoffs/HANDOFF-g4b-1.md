# G4b audit handoff 1 (device time 2026-11-20 ~07:15Z)

Auditor: fresh Claude agent (Cowork). Brief: BRIEF-audit-paper3-g4b.md.

## Done
- Snapshot of all inputs (reports A16-A20, B10, B13-B18, ALERT-B; paper3 src and notes; STEERING/DIGEST/PROTOCOL) in `snapshot/`, hashes in `SNAPSHOT-sha256.txt` (taken 06:38Z). REPORT-A-0021 not yet filed at 07:02Z (out of scope; A21 interim numbers not audited).
- Independent checks (scripts in `scripts/`, outputs in `out/`):
  - `ledger.py`: 65 exact arithmetic checks of quoted counts/ratios, 0 mismatches.
  - `pure_spinor.py`: Hilbert function of the 11 restricted pure-spinor quadrics on a random 9-plane mod p = (1,9,34,66,66,34,9,1,0); Gorenstein pairing perfect; dim V(6w5)=674817; Serre symmetry P(-d-10)=-P(d).
  - `cartan_invariants.py`: Spin(11)-invariant multiplicities in C_d (x) Lambda^k theta at (5,17),(6,16),(7,15) = 0,1,0.
  - `spinor_geometry.py`: tangent dim 23, B_ab rank 2 isotropic, rank 16 of d(lambda->B) on tangent; Cartan cone tangent 16 (singular locus).
  - `modular_check.py`: B13 marked means 2pi^3 zeta(3)/405 (w=6,12) and residue -4pi^3/9 (w=8,10); cusp constant -2pi^2 zeta(3)/135; Frobenius example E=(1/2,4xy/5), E^2=(1/4,0).
  - `protected_span.py`: generic 153 (symmetrized) / 159 (ordered) protected span, matches B10 153/2916.
  - `misc_checks.py`: Dirac-bracket inverse (delta - Gamma Gamma/9), Route-U polynomial identities, radion-row character algebra.
- Literature (WebFetch of arXiv PDFs; arxiv blocked for curl): CK 1212.5175 cutoff after (3.13) confirmed; x>-23, y>-12 confirmed; Cederwall (3.5)-(3.8) confirmed with his regularisation caveat; BN (3.22),(3.25),(3.26),(4.1),(4.8) confirmed; Barnich-Henneaux Thm 6.2 stated for irreducible first-class constraints; Barnich 9310167 = Hamiltonian anomaly descent (eqs 23,26,27); AGV v3 uses (section.n) numbering -> labels (63),(98)-(103) not found; Howe-Stelle 0211279 has no D=11 content; Bjornsson-Green give no normalized two-loop amplitude; GRV (4.12) cut 87s^6+s^4(t-u)^2 confirmed; Hahner-Saberi 5.4.3 confirmed (local PDF).

## Preliminary verdicts
G4b.1 (b); G4b.2 (b); G4b.3 (b); G4b.4 (b); G4b.5 text to write. No error affecting a released claim found so far.

## Next
Write AUDIT-paper3-g4b.md (verdict table, findings, proposed text + Old/New with verbatim checks, replay, hashes).
