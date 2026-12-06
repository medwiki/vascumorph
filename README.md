# VascuMorph

Browser-based vascular reconstruction, modeling, virtual navigation and morphological analysis. Research preview v0.8.0.

**Reconstruct. Explore. Quantify. Create.**

## Features

- Local CTA DICOM folder selection, HU windowing, axial navigation, seed selection and optional volumetric crop.
- Seed-adaptive high-HU bone suppression (Auto mode), guarded native-resolution refinement, optional adaptive signed-distance smoothing and 3D mesh generation.
- Virtual intravascular exploration with WASD, route planning, branch inlet candidates and synchronized camera pose.
- Persistent in-session measurements: distance, angle, diameter, cross-sectional area and route length; STL, PLY, OBJ and CSV export.
- Resizable viewports, millimetre scale bars and configurable color palettes. The Vessel overview mesh uses fixed #D1CDC4 base material, independent of theme.

## Architecture

The Python standard-library HTTP server serves static application assets only. A browser Web Worker runs Python numerical code through Pyodide/WebAssembly; WebGL 2 renders the model on the client. There is no DICOM upload or server computation API. Software runtime assets can be cached persistently; patient data are kept in volatile application memory. Explicit export creates a local download. This is not a guarantee against OS/browser swapping, extensions or crash dumps.

## Getting started

Requires Python 3.11+, a recent 64-bit Chrome or Edge browser with WebGL 2 and sufficient client memory (16–32 GB recommended, not a validated minimum). First setup requires network access for the self-hosted runtime; subsequent launches reuse installed dependencies.

Linux:

```sh
PYTHON=python3.11 bash start-linux.sh
```

Windows: run `start-windows.bat` with `python` on PATH.

Open http://127.0.0.1:8765. Select a local DICOM folder, choose the CT series, select a lumen seed in Axial CTA, and reconstruct. Inspect segmentation against original CTA before navigating or exporting. Z + left drag zooms; W + left drag changes window/level; hover over Axial CTA and press D to toggle the raw HU probe. See [high-HU segmentation notes](HIGH_HU_PATCH.md) for limitations and settings. Click the endoscope viewport for WASD. Enable Smooth vascular for model finishing, not unvalidated quantitative sizing.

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

## License

VascuMorph is licensed under the [Apache License 2.0](LICENSE) (SPDX: Apache-2.0). Third-party runtime components retain their respective licenses. The license applies to the project software, not patient data or third-party content. See [SECURITY.md](SECURITY.md) for deployment precautions.
