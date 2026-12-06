# High-HU reconstruction and axial HU probe

Apply these files over VascuMorph 0.8.0. No runtime reinstall or server changes are required.

- Auto (new UI default) chooses High-HU bone suppression when the median in a 1.5 mm spherical neighbourhood of the seed is at least 450 HU. Otherwise the existing Guarded native algorithm is used without changes.
- High-HU bone suppression estimates an enhancement-specific core band using the seed median and robust MAD estimate. A physical-radius opening of 2 mm at the default opening value suppresses thin links; the native-resolution boundary is recovered only near the resulting coarse lumen prior. The numeric manual HU fields apply to Guarded native and other legacy modes, not the adaptive high-HU mode. Review actual effective bands in the mesh information readout.
- Place the seed centrally in homogeneous contrast-enhanced blood, not on the wall or on bone. Use manual Guarded native for a different contrast range. Reduce Opening or adjust Guard margin if small branches are removed; this may allow additional leakage. CTA alone cannot always distinguish equal-HU connected bone or separate arterial and cardiac/venous structures. Inspect the segmentation overlay and use crop when needed.
- Axial CTA: hover over the image and press D to toggle the raw signed-HU tooltip. D again hides it. The D · HU button is an alternative. Readout uses the actual displayed voxel, updates with pointer/zoom/pan/slice and hides during unloaded slice transitions or when the pointer is outside the image. WASD in Virtual endoscope is unchanged.
- Vessel overview uses fixed base material #D1CDC4 independent of theme or palette; shading is retained. The Virtual endoscope retains its theme-dependent lumen color.
- No patient data are transmitted or persisted. Existing runtime cache and server mode remain unchanged.

Verification: eight native numerical tests passed, including the synthetic high-HU bone phantom and normal-HU equivalence. Chromium DOM interactions passed with a mocked worker and cameras. Actual browser WASM/WebGL execution has not been verified by these tests. Strong smoothing on a large actual sample exceeded the test time limit; its algorithm is unchanged. This remains research software, not clinically validated.
