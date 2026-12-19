"""Lid-driven cavity figures from the saved ParaView state.

Loads results/LDC_Paraview.pvsm (velocity magnitude + centreline profiles vs.
Ghia et al.), points it at the last frame of each cavity run and saves the
layout as a PNG in plots/. The state reads a .vtu file, so the run's final
legacy .vtk frame is first converted to .vtu (next to it, as final.vtu).

Usage:  pvpython --force-offscreen-rendering plots/ldc_plots.py
"""
import glob
import os

from paraview.simple import (FindSource, GetColorTransferFunction,
                             GetDisplayProperties, GetLayout, GetScalarBar,
                             GetViews, LoadState, Render, ResetSession,
                             SaveScreenshot, Show, Text)
from vtkmodules.util import numpy_support
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader
from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridWriter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STATE = os.path.join(ROOT, "results", "LDC_Paraview.pvsm")

# (run folder, legend label, output image)
RUNS = [
    ("ldc_n8_er0", "8x8 uniform", "ldc_re100_n8_uniform.png"),
    ("ldc_n8_er3", "8x8 + 3 wall refinements", "ldc_re100_n8_edge3.png"),
]
OLD_LABEL = "64x64 Elements"
# Series colours of plots/ldc_re100.png: u blue, v dark red.
SERIES_COLOR = {"velocity_0": (0.0, 0.33, 1.0), "velocity_1": (0.7, 0.0, 0.0)}
# Paths stored in the state when it was saved; rewritten for this checkout.
OLD_FILE = "/home/raphael/LNCC/MFEM/ldc/Cycle004600/proc000000.vtu"
OLD_RESULTS = "/home/raphael/LNCC/MFEM/results/"   # Ghia CSVs


def to_vtu(vtk_file, vtu_file):
    """Converts an MFEM legacy frame to the layout the state was built on:
    2-component velocity (series velocity_0/velocity_1), no cell arrays."""
    reader = vtkUnstructuredGridReader()
    reader.SetFileName(vtk_file)
    reader.ReadAllVectorsOn()
    reader.ReadAllScalarsOn()
    reader.Update()
    grid = reader.GetOutput()

    vel = numpy_support.vtk_to_numpy(grid.GetPointData().GetArray("velocity"))
    vel2 = numpy_support.numpy_to_vtk(vel[:, :2].copy(), deep=1)
    vel2.SetName("velocity")
    vel2.SetComponentName(0, "0")   # chart series velocity_0, as in the state
    vel2.SetComponentName(1, "1")
    grid.GetPointData().RemoveArray("velocity")
    grid.GetPointData().AddArray(vel2)
    while grid.GetCellData().GetNumberOfArrays():
        grid.GetCellData().RemoveArray(0)

    writer = vtkXMLUnstructuredGridWriter()
    writer.SetInputData(grid)
    writer.SetDataModeToBinary()  # appended mode fails to read back in PV 5.11
    writer.SetFileName(vtu_file)
    writer.Write()


def style_chart(view, new):
    """Replace OLD_LABEL in the legend, colour u/v as in ldc_re100.png and
    use the chart's own title (it reserves space above the top axis, unlike
    the floating Text1 of the state, which is hidden)."""
    view.ChartTitle = f"Lid-Driven Cavity Flow - Re = 100 - {new}"
    view.ChartTitleFontSize = 18
    for rep in view.Representations:
        if rep.GetXMLName() == "ChartTextRepresentation":
            rep.Visibility = 0
        if "SeriesLabel" not in rep.ListProperties():
            continue
        rep.SeriesLabel = [s.replace(OLD_LABEL, new) for s in rep.SeriesLabel]
        colors = list(rep.SeriesColor)
        for i in range(0, len(colors), 4):
            if colors[i] in SERIES_COLOR:
                colors[i + 1:i + 4] = [str(c) for c in SERIES_COLOR[colors[i]]]
        rep.SeriesColor = colors


def frame_square(view):
    """Same framing for every run: unit square centred, some margin."""
    view.CameraParallelProjection = 1
    view.CameraFocalPoint = [0.5, 0.5, 0.0]
    view.CameraPosition = [0.5, 0.5, 3.35]
    view.CameraViewUp = [0.0, 1.0, 0.0]
    view.CameraParallelScale = 0.75


def style_render_view(view):
    """Match the look of plots/ldc_re100.png: rainbow map, horizontal colour
    bar, title, both centreline probes drawn."""
    lut = GetColorTransferFunction("velocity")
    lut.ApplyPreset("Rainbow Uniform", True)
    lut.VectorMode = "Magnitude"
    lut.RescaleTransferFunction(0.0, 1.0)

    bar = GetScalarBar(lut, view)
    bar.Title = "Velocity Magnitude"
    bar.ComponentTitle = ""
    bar.Orientation = "Horizontal"
    bar.WindowLocation = "Lower Center"
    bar.RangeLabelFormat = "%-#6.1e"

    for probe in ("PlotOverLine1", "PlotOverLine2"):
        Show(FindSource(probe), view)

    title = Text(Text="Lid-Driven Cavity Flow - Re=100 - Velocity Magnitude")
    rep = Show(title, view)
    rep.WindowLocation = "Upper Left Corner"
    rep.FontSize = 18

    view.OrientationAxesVisibility = 0


for run, label, image in RUNS:
    frames = sorted(glob.glob(os.path.join(ROOT, "results", run, "proc*.vtk")))
    if not frames:
        raise SystemExit(f"no frames in results/{run}: run ./run_all.sh first")

    # Final (steady) frame of this run, loaded in place of the state's file;
    # the probes and the render view keep their settings.
    vtu = os.path.join(ROOT, "results", run, "final.vtu")
    to_vtu(frames[-1], vtu)
    state = os.path.join(ROOT, "results", run, "ldc_state.pvsm")
    with open(STATE) as f:
        text = f.read()
    assert OLD_FILE in text, f"{OLD_FILE} not found in {STATE}"
    with open(state, "w") as f:
        f.write(text.replace(OLD_FILE, vtu)
                .replace(OLD_RESULTS, os.path.join(ROOT, "results") + "/"))
    ResetSession()
    LoadState(state)

    for view in GetViews():
        if view.GetXMLName() == "XYChartView":
            style_chart(view, label)
        else:
            style_render_view(view)
    Render()
    # The first render may reset the camera, so the framing is set after it.
    for view in GetViews():
        if view.GetXMLName() == "RenderView":
            frame_square(view)

    out = os.path.join(ROOT, "plots", image)
    SaveScreenshot(out, GetLayout(), ImageResolution=[1341, 729])
    print(f"wrote {out}  (from {os.path.relpath(frames[-1], ROOT)})")
