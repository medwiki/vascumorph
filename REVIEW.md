# Release review — v0.8.0

Consolidated v0.7.0 plus patches 0.7.1–0.7.4. Renamed UI/server/export headers to VascuMorph and included favicon. Removed stale password instructions and private CTA-specific test fixtures/coordinates. Removed obsolete mock worker test superseded by cache-aware protocol test (old mock lacked mandatory runtime generation header). Kept cache identity for upgrade compatibility. Strengthened installer cached-manifest path and core-file checks.

## Verified in this release

- Native Python: six engine tests, three smoothing/branch tests, two HTTP test cases (each tests local/public mode and numerous assertions).
- Synthetic DICOM reader: 209,715,200 voxels; dimension 1025; 8200 slices.
- JavaScript: syntax check of all static scripts; three mocked cache/client/worker protocol scripts passed.
- Static exact allowlist, Host/Origin checks, upload rejection, cache header behavior tested via live local HTTP connections.

## Open findings and release caveats

- High: A compromised hosting origin or dependency can execute code in the client; disabling common worker networking primitives is defense in depth, not a security sandbox. Use dedicated HTTPS origin, read-only deployments and audited dependencies.
- High: actual WASM + WebGL end-to-end and patient-data network isolation have not been independently verified; do not use identifiable clinical data until verified.
- Medium: dependency provenance and vulnerability audit incomplete; Pyodide core files acquired over HTTPS, package wheels checked against upstream lock hashes. Do not treat this as independent supply-chain verification. CI dependency resolution is unpinned.
- Medium: public anonymous access can exhaust network bandwidth/connection slots. Use proxy connection/rate limits and monitor resources; no 2 GB load test performed.
- Medium: runtime cache retains old generations until browser eviction; deploy runtime files atomically and restart server when changing them. Do not mutate files under immutable URLs while running.
- Medium: no comprehensive fuzzing of DICOM parser, and client memory exhaustion remains possible. Clinical geometry is unvalidated, and smoothing may distort pathology.
- No native Windows, full browser rendering or independent penetration testing performed in this consolidation. Browser DOM test is retained but not rerun here. GitHub Actions workflow added but not executed on GitHub.

This is a targeted source review, not a complete security audit or clinical validation.
