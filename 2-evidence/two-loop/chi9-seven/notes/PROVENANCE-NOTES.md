# Input provenance during the eight-hour reconstruction

All task rebuilds run through `SAFE-RUN.py`, whose audit hook rejects filesystem mutation outside this private `chi9-seven` folder. The public I8 tree is treated as read-only. Source imports are copied into private subfolders before executing archive code.

The first authentication pass checked 915 declared imports and 148 additional exact archive copies. No declared original or private imported file differed from its recorded import hash. A further primitive-child dependency set was subsequently copied and will be included by the final authentication pass. `INPUT-HASHES.json` records source paths, original hashes, private hashes, and copy manifests. It distinguishes genuine imported data from regenerated calculation outputs.

The shared public tree changed during the run. The initial snapshot contained 737 files. The first comparison found 862 files: 125 additions, no removals, and nine modified existing files. The modifications were the project overview PDF/source, public claims/readme/audit/index files, and the two release zip archives. The order-three paper, order-three code, seven-field provenance records, and existing two-loop inputs used in this task were unchanged. Both snapshots and the classified differences are retained in `PUBLIC-INITIAL-HASHES.json`, `PUBLIC-CURRENT-HASHES.json`, and `PUBLIC-EXTERNAL-CHANGES.json`. These observations do not identify which external actor changed the shared tree.

The updated CLAIMS.yaml still records `open-chi9` with the 2,234-coordinate / 1,472-remaining-condition bounds and keeps the two-loop cancellation relation conditional on the classical restoration. Newly added first-order/torsion and toy-model material does not supply the missing order-three seven-field source/jet presentation. The new first-order uniqueness statement is at weight eight and does not normalize away the weight-twenty quartic seed candidates retained in `LOWER-CHOICES.md`.

The final public comparison reports concurrent changes rather than asserting that the entire shared tree stayed unchanged. `MANIFEST.json` will authenticate the completed report, scripts, certificates, and cached rows after the reconstruction jobs have stopped. Hashes provide provenance and integrity; the arithmetic replay and stated geometric imports carry the mathematical assertions.


The complete authentication pass at approximately 02:24 UTC checked 1,035 declared imports and 151 additional exact copies. There were zero changed original inputs and zero private regenerated differences. The public comparison still found 862 current files and the same 134 differences from the initial snapshot. Final authentication and artifact hashing are performed again after the remaining jobs stop.


The 02:57 UTC authentication, after the private replay data-root repair, checked 1,035 declared imports and 161 additional exact copies: zero changed originals and zero private imported-data differences. The public tree remained at 862 files with the same 134 differences from the initial snapshot. The used order-three inputs remained unchanged.
