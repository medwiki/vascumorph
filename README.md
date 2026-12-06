# VascuMorph

Browser-based vascular reconstruction, modeling, virtual navigation and morphological analysis. Research preview v0.9.4 (workspace-only variant of v0.9.3).

**Reconstruct. Explore. Quantify. Create.**

## Features

- Local CTA DICOM folder selection, HU windowing, axial navigation, seed selection and optional volumetric crop.
- Seeded lumen segmentation, native-resolution refinement, optional adaptive signed-distance smoothing and 3D mesh generation.
- Virtual intravascular exploration with WASD, route planning, branch inlet candidates and synchronized camera pose.
- Persistent in-session measurements: distance, angle, diameter, cross-sectional area and route length; STL, PLY, OBJ and CSV export.
- Resizable viewports, millimetre scale bars and built-in themes (fixed Vessel overview surface color #D1CDC4).

## Architecture

The Python standard-library HTTP server serves static application assets only. A browser Web Worker runs Python numerical code through Pyodide/WebAssembly; WebGL 2 renders the model on the client. There is no DICOM upload or server computation API. Software runtime assets can be cached persistently; patient data are kept in volatile application memory. Explicit export creates a local download. This is not a guarantee against OS/browser swapping, extensions or crash dumps.

## Getting started

Requires Python 3.11+, a recent 64-bit Chrome or Edge browser with WebGL 2 and sufficient client memory (16–32 GB recommended, not a validated minimum). First setup requires network access for the self-hosted runtime; subsequent launches reuse installed dependencies.

Linux:

```sh
PYTHON=python3.11 bash start-linux.sh
```

Windows: run `start-windows.bat` with `python` on PATH.

Open http://127.0.0.1:8765. Select a local DICOM folder, choose the CT series, select a lumen seed in Axial CTA, and reconstruct. Inspect segmentation against original CTA before navigating or exporting. Z + left drag zooms; W + left drag changes window/level. Click the endoscope viewport for WASD. Enable Smooth vascular for model finishing, not unvalidated quantitative sizing.

## Deployment

Edit `config.toml`:

```toml
mode = "server"
[local]
port = 8765
open_browser = false
[server]
bind = "127.0.0.1"
port = 8765
domain = "angio.example.com"
https_port = 443
```

Use a dedicated HTTPS origin and reverse proxy, retaining Host and response security headers. No application password is required. See [SECURITY.md](SECURITY.md). Install runtime assets before starting a read-only service. Do not expose the raw Python port to the public Internet. A 2 GB GPU-free server is an intended deployment target, not a tested capacity guarantee.

## Testing and limitations

See [REVIEW.md](REVIEW.md). Native numerical and HTTP tests do not prove actual browser WASM or WebGL compatibility. Clinical accuracy, anatomical branch recognition, security against independent attackers and dependency vulnerability status are not certified. This is research software, not a validated medical device. Exported meshes describe the reconstructed lumen, not the arterial wall. Smoothing can remove genuine pathology. Browser memory limits can still prevent large reconstructions.

No patient images, patient-specific test coordinates, or downloaded runtime binaries are included in this repository. The test data are synthetic. Do not commit medical images or clinical exports.

## Experimental tubular branch recovery (v0.9.0)

Choose **High-HU + tubular branch recovery (experimental)** to recover narrow, less-enhanced branches after the guarded arterial core is constructed. This requires native resolution; large ROIs use tiled connectivity and haloed Hessian/dilation processing. The former branch-specific and shared reconstruction ROI/mesh rejection limits are removed in v0.9.4; physical memory and browser limits remain. It may include tubular bone or nonarterial structures; compare against the original Auto result and inspect axial overlays. Mask NPZ export includes spatial metadata; route smoothing now anchors each snapped waypoint. See `REVISION.md` for validation limits.

## Guided aortic corridor (v0.9.1)

Enable Guided vertebra suppression or Aortic tree in Lumen reconstruction. Set a central intraluminal seed if not already set; the axial click mode automatically switches to Add aortic landmarks. Mark 2–32 ordered intraluminal landmarks along the desired aortic path. Use Add aortic landmarks to resume selection after navigation; these points are independent of navigation waypoints. Select the tubular branch mode with Guided vertebra suppression for local branch recovery. Aortic tree replaces the former trunk-only option: it independently recovers connected tubular branches after the protected trunk is reconstructed. Automatic recovery uses a bounded neighborhood and rejects oversized connected extensions; optional Keep branch and Exclude branch points refine it. It is not an automatic anatomical classifier. This is a positive path-based geometric constraint, not a bone, heart or lung segmentation mask. Inspect the CTA overlay; nearby ostial stubs and residual false positives are possible. Strong vascular smoothing is disabled in these guided modes. See `AORTIC_GUIDANCE.md`.

## DICOM session and landmark selection (v0.9.2)

Selected local files and the scanned series index are retained in the active tab; Reload DICOM or select a different available CT series without choosing the files again. Choosing a replacement file set does not replace the active CTA until Load DICOM is pressed. A failed load discards the stale decoded volume but retains the selected files for retry. Clear session/data or close the tab to release the files and worker; no patient data are written to persistent application storage. Guided reconstruction requires one intensity seed and separate ordered landmarks; the reconstruction button remains disabled until both requirements are met. See `SESSION_UPDATE.md`.

## Aortic tree and sidebar (v0.9.3)

See `AORTIC_TREE_UPDATE.md` for the new branch-preserving cardiac/pulmonary suppression workflow, limitations and tests. The left panel uses wrapping, bounded control widths and independent desktop scrolling.

## Workspace-only variant (v0.9.4)

This release derives directly from the original v0.9.3 archive. The numerical engine differs only by removal of six reconstruction-size rejection checks. There is no WebGPU backend, later segmentation change, later mesh algorithm, or Stop button. Drag view titles or use the ↗ button to open separate browser windows; close them or use ↙ to redock. Keep the main tab open and allow same-origin popups. The workspace scrolls gradually during vertical resize. Theme and scalar reconstruction settings are remembered locally; no patient data or points are persisted. See `WORKSPACE_UPDATE.md` for clean replacement of later versions, tests, and limitations.

## License

Licensed under Apache-2.0; see LICENSE. Third-party runtime dependencies retain their respective licenses.
