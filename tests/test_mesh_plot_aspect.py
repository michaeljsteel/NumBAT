"""Tests for mesh plot aspect-ratio handling."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.append(str(Path(__file__).resolve().parents[1] / "backend"))

from numbat.plotting import mesh as mesh_plotting


@pytest.mark.parametrize("aspect", [1, 2])
def test_plot_mesh_applies_aspect_to_both_plots(tmp_path, monkeypatch, aspect):
    coordinates = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    triangles = [((0, 1, 2), 1)]
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(
        mesh_plotting,
        "_read_msh_in_um",
        lambda *_: (coordinates, triangles, set()),
    )

    applied_aspects = []
    original_subplots = mesh_plotting.plt.subplots

    def capture_subplots(*args, **kwargs):
        figure, axes = original_subplots(*args, **kwargs)
        original_savefig = figure.savefig

        def capture_savefig(*save_args, **save_kwargs):
            applied_aspects.append(axes.get_aspect())
            original_savefig(*save_args, **save_kwargs)

        figure.savefig = capture_savefig
        return figure, axes

    monkeypatch.setattr(mesh_plotting.plt, "subplots", capture_subplots)

    mesh_plotting.plot_mesh(
        tmp_path, tmp_path, "mesh", "test-mesh", combo_plot=False,
        domain_x_nm=1000.0, aspect=aspect,
    )

    assert applied_aspects == [aspect, aspect]
