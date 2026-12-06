# v0.9.0 research revision (unreleased)

- Experimental, explicit native-grid tubular branch recovery, with tiled scale-normalized Hessian filtering at 0.65, 1.0, 1.6 and 2.4 mm; original Auto mode unchanged.
- Lower recovery bound max(140, seed median - 360) HU; negative transverse curvatures, minimum curvature 18 HU, transverse eigenvalue ratio at least 0.55 and longitudinal/transverse ratio at most 0.55. Dilate candidate ridges 1.2 mm and intersect intensity band; seed-connected union with the guarded main core. Search bounds extend by 30 mm, subject to crop and the original v0.9.0 80M-voxel limit (removed in v0.9.1). Not a trained anatomical classifier.
- Preserve every snapped route waypoint during smoothing; check sampled paths for boundary crossing, fail when no valid candidate route remains. Mask NPZ export with voxel-to-patient metadata.
- Experimental ablation options are internal benchmark parameters, not recommended clinical settings.
- Tested using synthetic phantoms only. Native regression and reproducibility logs are included in the manuscript's benchmark supplement. Full WebAssembly execution and independent security testing have not been verified; the current environment cannot download runtime assets, and its Chromium WebGL 2 is unavailable. Browser tests distinguish mocked interactions from real rendering.
- This is not a clinical device, and prior software license and security architecture remain in effect. The repository revision preceding this archive remains the public baseline; the archive is a research candidate, not a released tag.

## v0.9.1 update
See AORTIC_GUIDANCE.md for the new guided path geometry, large ROI processing and verification. The v0.9.0 manuscript benchmark remains tied to its original source snapshot.
