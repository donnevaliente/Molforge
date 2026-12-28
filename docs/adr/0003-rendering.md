# ADR-0003: 3D rendering uses VTK with instanced glyphs and impostors ⚑

**Status:** Accepted 2026-11-15

**Context.**
- We need 1M+ atoms on a 6 GB laptop GPU, fast picking, selection halos, the cell, multiple viewports, and image and video export.
- Probe: VTK 9.7.2 rendered **1,000,000 spheres** offscreen on the RTX 4050. The first frame took 1.06 s with instanced glyphs and 1.38 s with impostors, and both were interactive afterwards.

**Decision.** VTK 9.7 embedded through `QVTKRenderWindowInteractor` (via `pyvistaqt`), with raw-VTK rendering code behind our own `Renderer` interface.

| Level of detail | Atoms | Spheres | Bonds |
|---|---|---|---|
| Full | ≤ 300k (configurable) | `vtkGlyph3DMapper`, GPU-instanced sphere mesh with per-instance scale and colour | Instanced cylinders (two half-bonds, element-coloured) |
| Large | > 300k | `vtkPointGaussianMapper` with a ray-cast sphere-impostor shader (one vertex per atom) | Lines or hidden |

- Picking uses `vtkHardwareSelector` (ID buffer), so it costs the same per click at any atom count.
- NumPy arrays are shared zero-copy (`numpy_to_vtk`). Trajectory playback swaps only the position buffer.
- Video export renders offscreen and encodes with ffmpeg (LAMMPS already ships an `ffmpeg.exe`, and `imageio-ffmpeg` is the fallback).

**Alternatives.**
- pyqtgraph-OpenGL: no instancing or impostors, and slow picking above about 10⁵ atoms.
- Custom moderngl/OpenGL 4.5: fastest, but we would have to build picking, text and export ourselves. **This is the fallback** behind the `Renderer` interface.
- VisPy: a smaller ecosystem.

**Consequences.** About 100 MB of VTK in the bundle. Headless rendering works for CLI and HPC image export.

**⚑ Sign-off:** VTK as the rendering engine.
