#!/bin/bash
# Controller run of PROOF-S3-DRAFT.md section 5, steps 1-8 (30 Nov 2026).
# Run from anywhere; WORK is the I8-workspace/work directory. Outputs only into $OUT.
set -u
WORK="$HOME/mnt/nLab materials/I8-workspace/work"
OUT="$WORK/proof-over-Q/run-p1-p4"
mkdir -p "$OUT"
cd "$WORK"
one() { nice -n 19 taskset -c 0 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 "$@"; }
R1="$WORK/s3-run/results/s3_result.json"
R2="$WORK/s3-run-p2/results/s3_result.json"
R3="$WORK/s3-run-p345/s3_result_67108819.json"
R4="$WORK/s3-run-p345/p4/s3_result_67108777.json"
F1="$WORK/s3-run/results/readout.txt"
F2="$WORK/s3-run-p2/READOUT-67108837.json"
F3="$WORK/s3-run-p345/READOUT-67108819.json"
F4="$WORK/s3-run-p345/p4/READOUT-67108777.json"
log() { echo "[$(date -u +%FT%TZ)] $*" | tee -a "$OUT/RUN-LOG.txt"; }
step() { local n="$1"; shift; log "STEP $n start"; ( "$@" ) > "$OUT/STEP-$n.txt" 2>&1; local rc=$?; log "STEP $n exit $rc"; echo "$rc" > "$OUT/STEP-$n.rc"; }

s1() {
  (cd char0/outbox && one sha256sum -c COMMIT-four-primes.txt COMMIT-char0-classical.txt COMMIT-char0.txt) &&
  (cd audit-parent && one sha256sum -c COMMIT-VERIFY-four-primes.txt COMMIT-VERIFY-char0-classical.txt COMMIT-VERIFY-char0.txt) &&
  (cd orientation/outbox && one sha256sum -c COMMIT-exchange.txt) &&
  (cd crt-consumer-G1/outbox && one sha256sum -c COMMIT-crt-consumer.txt COMMIT-crt-consumer-followup1.txt COMMIT-crt-consumer-p2.txt) &&
  one sha256sum -c twisted/shared/TWISTED-STATUS-ADDENDUM-04.sha256
}
s2() { (cd char0 && one sha256sum -c outbox/FOUR-PRIME-VERIFY.sha256 && one python3 -B four_prime_bound.py | one cmp - outbox/FOUR-PRIME-BOUND.json && echo "L1 certificate: identical"); }
s3() {
  sha256sum "$R1" "$R2" "$R3" "$R4" &&
  (cd s3-run-p345 && sha256sum -c SHA256SUMS-67108819) &&
  (cd s3-run-p345/p4 && sha256sum -c SHA256SUMS-67108777) &&
  cat s3-run-p345/COLLECT-67108819.txt s3-run-p345/p4/COLLECT-67108777.txt &&
  cat s3-run-p345/RUN-INFO-67108819.json; echo; cat s3-run-p345/p4/RUN-INFO-67108777.json; echo
}
s4() {
  cd strategy/agent-B/stages/package-v1.1 &&
  for i in 2 3 4; do eval R=\$R$i; echo "== frozen readout p$i: $R"; one python3 -I -B readout.py "$R" --json "$OUT/OUT-$i.json" || return 1; done
}
s5() {
  cd crt-consumer-G1 && one python3 -I -B consume.py --dx 2417884094545920000 --bound 4783217051294004635153056990494 \
    --frozen 67108859="$F1" --frozen 67108837="$F2" --frozen 67108819="$F3" --frozen 67108777="$F4" \
    --json "$OUT/SUMMARY-p1-p4.json" "$R1" "$R2" "$R3" "$R4"
}
s6() { cd char0 && one python3 -B four_prime_bound.py --recover "$R1" "$R2" "$R3" "$R4" > "$OUT/RECOVERED-p1-p4.json"; rc=$?; echo "exit $rc; wrote RECOVERED-p1-p4.json ($(wc -c < "$OUT/RECOVERED-p1-p4.json") bytes)"; return $rc; }
s7() { one python3 -I -c "import json,sys;a=[int(x) for x in json.load(open(sys.argv[1]))['Y']];b=[int(x) for x in json.load(open(sys.argv[2]))['numerators']];print(len(a),len(b));print(a==b)" "$OUT/SUMMARY-p1-p4.json" "$OUT/RECOVERED-p1-p4.json"; }
s8() { cd crt-consumer-G1 && one python3 -I -B consume.py --selftest && one python3 -I -B followup1_tests.py; }

log "controller run of PROOF-S3 section 5 begins"
step 1 s1; step 2 s2; step 3 s3; step 4 s4; step 5 s5; step 6 s6; step 7 s7; step 8 s8
(cd "$OUT" && sha256sum STEP-*.txt OUT-*.json SUMMARY-p1-p4.json RECOVERED-p1-p4.json RUN-LOG.txt > TRANSCRIPTS.sha256 2>/dev/null)
log "DONE"
