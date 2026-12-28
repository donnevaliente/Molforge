"""Whether VTK can render off screen here, tried in a child process (a CI runner without OpenGL 3.2 can crash it)."""
import functools
import subprocess
import sys

PROBE = """
import vtk
w = vtk.vtkRenderWindow(); w.SetOffScreenRendering(1); w.SetSize(32, 32)
r = vtk.vtkRenderer(); w.AddRenderer(r)
s = vtk.vtkSphereSource(); m = vtk.vtkPolyDataMapper(); m.SetInputConnection(s.GetOutputPort())
a = vtk.vtkActor(); a.SetMapper(m); r.AddActor(a); r.ResetCamera(); w.Render()
f = vtk.vtkWindowToImageFilter(); f.SetInput(w); f.ReadFrontBufferOff(); f.Update()
assert f.GetOutput().GetDimensions()[:2] == (32, 32)
print("ok")
"""


@functools.lru_cache(maxsize=1)
def offscreen_ok() -> bool:
    try:
        r = subprocess.run([sys.executable, "-c", PROBE], capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return r.returncode == 0 and r.stdout.strip().endswith("ok")
