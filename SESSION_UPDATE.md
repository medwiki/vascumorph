# VascuMorph v0.9.2: session lifecycle and landmark controls

## Changes
- Keep the selected FileList and an in-tab snapshot of File references after DICOM loading. Retain worker file references and scanned series metadata to allow repeated series selection without reselecting files. Only one decoded volume is kept; opening another series releases the previous engine before decoding. Patient files are not cached on disk or uploaded by the application.
- A replacement selection is pending until Load DICOM. Disable file and series selectors during computation. Invalidate stale slice requests, mesh, seeds, landmarks, route, measurements and overlays before a new load. On load failure, display an explicit no-active-CTA state and retain the selection for retry. Close the worker and reload on Clear session/data.
- Separate the central intensity seed, ordered reconstruction landmarks, and navigation waypoints. Enabling either guided checkbox automatically selects the appropriate click mode: Set seed if needed, Add aortic landmarks otherwise. Placing a seed in guided mode switches to landmarks. Cyan A1, A2... markers and a dedicated list, undo and clear show selection state. Two to 32 landmarks, with at least 3 mm between consecutive points, are required. Reconstruct is disabled until the seed and landmark requirements are satisfied. For ordinary reconstruction only one seed is required. Navigation points and landmarks persist across reconstruction and are cleared for a new series.
- Remove Color palette section, custom theme option and associated JS handlers; built-in themes remain. Remove ordinal numbers from sidebar headings. Keep #D1CDC4 overview base color.
- No changes to segmentation engine, branch recovery, guided corridor math, resource limits, or server/runtime files.

## Tests
- Native DICOM series lifecycle: real synthetic DICOM byte streams, repeated series switching, invalid series rejection/recovery and replacement dataset.
- Native loader stress: 209,715,200 voxels, 1025-pixel dimension, 8200 slices.
- Native engine (8), revision (2), guided/large ROI (5), static server and runtime cache (2) tests passed.
- All JavaScript syntax and mocked client/worker/cache protocol tests passed.
- Chromium DOM tests: real browser file-picker selection, reload, replacement folder, simulated multi-series switch, failure/retry, repeated reconstruction, axial mouse clicks, separate navigation and landmarks, fixed material, HU probe, measurements and gestures. Worker numerical replies and cameras are mocked in these tests.
- Live browser integration test updated to exercise actual file retention and guided reconstruction when runtime is installed. Full WASM/WebGL integration was not independently executed in this environment. Real CTA segmentation accuracy and clinical validity are not established by this patch. No patient data are included.

## Installation
Extract the v0.9.2 update into an existing v0.9.1 installation. Restart the static service if it uses startup asset indexing, then close/reopen or hard-refresh the tab. A page refresh clears the old in-memory study; select the CTA again once after installing. Runtime reinstall not needed. Back up locally customized files first.
