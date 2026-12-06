# VascuMorph v0.9.4

Clean derivative of v0.9.3, excluding all later numerical changes. No WebGPU, Stop control, altered Hessian implementation, slab meshing, or later bone pruning. The original mesh algorithm remains intact.

## Install over any existing v0.9.x installation

Extract this full archive to a separate directory, not into the current installation. On your CentOS server, stop the service first. From the extracted directory:

```bash
systemctl stop virtual-angioscopy
python3.11 install_workspace.py /storage/va
systemctl start virtual-angioscopy
```

The installer verifies source checksums, replaces the static application directory (including obsolete GPU/mesh modules), preserves the existing config.toml, installed static/runtime directory, and service definition, and retains the previous application code in a hidden .v093w-backup-* folder. It is intended for the standard existing local-runtime installation; custom symlink deployments need manual installation. Refresh the browser with Ctrl+F5. Allow popup windows. No runtime reinstall is required if the original Pyodide 0.29.4 runtime is intact.

## Scope of changes

Removed the 3-million-triangle rejection, 65-million coarse ROI rejection, both 220-million native ROI rejections, and 8-million guided-path / 20-million branch-retention search-volume rejections. Retained the anatomical pruning rules, marker-computation budgets and navigation-only route ROI safeguards of v0.9.3. Actual RAM, WebAssembly, mesh index and file-format limits cannot be removed. This is not a memory-streaming redesign.

Four views detach into independent browser windows with original panel controls and shared worker. Drag titles or use ↗. Close or use ↙ to dock. Keep the original tab open; popup blockers must permit this origin. Edge scrolling during vertical resize uses a maximum nominal speed of 220 CSS pixels per second. Desktop side and workspace scrolling are independent. Theme and scalar Lumen reconstruction parameters use a separate origin-local preference key; patient-specific data remain volatile. Old WebGPU-era preferences are not imported.

## Verified tests

- Native connected synthetic stress fixture: 3,500,732 triangles; 1,750,368 vertices; binary STL 175,036,684 bytes, zero Taubin passes, native computation.
- Original engine tests 8/8; aortic guidance tests 7/7, including 81.312-million-voxel branch recovery and systemic branch preservation; revision tests 2/2.
- Static server/cache and mocked client/worker protocols passed.
- Chromium real layout and four simultaneous popup windows: passed with mocked worker/cameras. Redocking, detached CTA HU control, theme sync, title drag, gradual edge scrolling, retained reconstruction preferences (storage test double), malformed/blocked storage, existing DICOM and UI tests passed.
- Full browser Pyodide/WebGL execution and large-mesh rendering on actual client hardware remain unverified. The stress fixture is synthetic, not evidence of clinical accuracy.

No patient files or runtime binary dependencies are included. Source repository: https://github.com/medwiki/vascumorph. Historical documentation in the package describes the versions indicated in its titles; this update takes precedence over old resource-limit statements.
