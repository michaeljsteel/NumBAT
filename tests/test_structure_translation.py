"""Tests for structure-level translation during mesh generation."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
from matplotlib.figure import Figure
from scipy.spatial import cKDTree

sys.path.append(str(Path(__file__).resolve().parents[1] / "backend"))

import numbat
from numbat import materials, runtime
from numbat.geometry.structure import Structure
from numbat.mesh import templates
from numbat.mesh.fem import FemMesh
from numbat.mesh.gmsh_io import read_msh2_mesh
from numbat.mesh.mail import MailData
from numbat.plotting.modes import PlotParams2D
from numbat.solvers import sbsgain, strain_sampling
from numbat.solvers.modecalcs import ACSimulation, Simulation


@pytest.fixture
def nbapp(tmp_path, monkeypatch):
    monkeypatch.setattr(numbat._SingletonMeta, "_instances", {})
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    monkeypatch.setattr(runtime, "path_scratch", lambda: scratch)
    prefs = tmp_path / "numbat.toml"
    prefs.write_text("")
    return numbat.NumBATApp(
        "translation", outdir=str(tmp_path / "out"), user_settings_file=str(prefs)
    )


def build_rectangular(app, **kwargs):
    return app.make_structure(
        "rectangular", 1500.0, 1000.0, 300.0, 280.0,
        material_bkg=materials.make_material("Vacuum"),
        material_a=materials.make_material("Si_2016_Smith"),
        lc_bkg=0.15, lc_refine_1=2.5, lc_refine_2=2.5,
        **kwargs,
    )


@pytest.mark.parametrize("translation", [
    None, (1,), (1, 2, 3), "ab", (1, "2"), (True, 2),
    (float("nan"), 0), (0, float("inf")), np.array(1.0), (10**400, 0),
])
def test_invalid_translations_are_rejected(translation):
    structure = Structure.__new__(Structure)
    with pytest.raises(ValueError, match="translation"):
        structure._clean_and_handle_args_and_parameters(
            "rectangular", 1500, 1000, lc_bkg=0.1,
            direct_call=False, xy_translation=translation,
        )


@pytest.mark.parametrize("kwargs,expected", [
    ({}, (0, 0)),
    ({"xy_translation": (1.5, -2.0)}, (1.5, -2.0)),
    ({"x_translation": 3.0}, (3.0, 0)),
    ({"y_translation": -4.0}, (0, -4.0)),
    ({"x_translation": 3.0, "y_translation": -4.0}, (3.0, -4.0)),
])
def test_translation_options(kwargs, expected):
    structure = Structure.__new__(Structure)
    structure._clean_and_handle_args_and_parameters(
        "rectangular", 1500, 1000, lc_bkg=0.1, direct_call=False, **kwargs
    )
    assert structure.translation == expected
    assert not structure.all_params.keys() & {"xy_translation", "x_translation", "y_translation"}


@pytest.mark.parametrize("kwargs", [
    {"translation": (0, 0)},
    {"xy_translation": (0, 0), "x_translation": 0},
    {"xy_translation": (0, 0), "y_translation": 0},
    {"x_translation": None}, {"y_translation": True},
    {"x_translation": float("inf")}, {"y_translation": "1"}, {"x_translation": 10**400},
])
def test_conflicting_or_invalid_translation_options(kwargs):
    structure = Structure.__new__(Structure)
    with pytest.raises(ValueError, match="translation"):
        structure._clean_and_handle_args_and_parameters(
            "rectangular", 1500, 1000, lc_bkg=0.1, direct_call=False, **kwargs
        )


def mesh_bounds(mesh):
    return np.array([mesh.min(axis=0), mesh.max(axis=0)])


@pytest.mark.parametrize("translation", [(200.0, -100.0), (-125.0, 230.0)])
def test_translated_rectangular_geometry_mesh_and_mail(nbapp, translation):
    original = build_rectangular(nbapp)
    shifted = build_rectangular(nbapp, xy_translation=translation)

    assert shifted.translation == translation
    assert "xy_translation" not in shifted.all_params
    original_base = Path(original.mesh_mail_fname).with_suffix("")
    shifted_base = Path(shifted.mesh_mail_fname).with_suffix("")
    assert "Translate" not in original_base.with_suffix(".geo").read_text()
    assert "Translate" in shifted_base.with_suffix(".geo").read_text()

    normalised_shift = np.asarray(translation) / original.domain_x
    mesh_a, triangles_a, _ = read_msh2_mesh(original_base.with_suffix(".msh"))
    mesh_b, triangles_b, _ = read_msh2_mesh(shifted_base.with_suffix(".msh"))
    np.testing.assert_allclose(
        mesh_bounds(mesh_b) - mesh_bounds(mesh_a),
        np.tile(normalised_shift, (2, 1)), atol=1e-12,
    )
    assert {material for _, material in triangles_a} == {
        material for _, material in triangles_b
    }

    mail_a, mail_b = MailData(original.mesh_mail_fname), MailData(shifted.mesh_mail_fname)
    bounds_a = mesh_bounds(np.column_stack((mail_a.v_x, mail_a.v_y)))
    bounds_b = mesh_bounds(np.column_stack((mail_b.v_x, mail_b.v_y)))
    np.testing.assert_allclose(bounds_b - bounds_a, np.tile(normalised_shift, (2, 1)), atol=1e-12)
    assert set(mail_a.v_elts_mat) == set(mail_b.v_elts_mat)

    fem_a, fem_b = FemMesh(), FemMesh()
    fem_a.build_from_gmsh_mail(original)
    fem_b.build_from_gmsh_mail(shifted)
    limits_a = np.array(fem_a.get_xy_limits()).reshape(2, 2)
    limits_b = np.array(fem_b.get_xy_limits()).reshape(2, 2)
    np.testing.assert_allclose(
        limits_b - limits_a, np.repeat(np.asarray(translation)[:, None] / 1000, 2, axis=1),
        atol=1e-12,
    )


def test_explicit_zero_translation_preserves_geo(nbapp):
    default = build_rectangular(nbapp)
    zero = build_rectangular(nbapp, xy_translation=(0, 0))
    assert default.translation == zero.translation == (0, 0)
    assert Path(default.mesh_mail_fname).with_suffix(".geo").read_text() == (
        Path(zero.mesh_mail_fname).with_suffix(".geo").read_text()
    )


def test_scalar_translations_move_mesh_in_both_directions(nbapp):
    structure = build_rectangular(nbapp, x_translation=200.0, y_translation=-100.0)
    assert structure.translation == (200.0, -100.0)
    mail = MailData(structure.mesh_mail_fname)
    coords = np.column_stack((mail.v_x, mail.v_y))
    np.testing.assert_allclose(
        mesh_bounds(coords), [[-0.5 + 200 / 1500, -500 / 1500 - 100 / 1500],
                              [0.5 + 200 / 1500, 500 / 1500 - 100 / 1500]],
        atol=1e-12,
    )


def build_isosceles(app, **kwargs):
    params = {
        "base_width": 600.0, "peak_height": 400.0,
        "material_bkg": materials.make_material("Vacuum"),
        "material_a": materials.make_material("Si_2016_Smith"),
        "lc_bkg": 0.15, "lc_refine_1": 2.0, "lc_refine_2": 3.0,
        **kwargs,
    }
    return app.make_structure(
        "vertical_isosceles_triangle", 1500.0, 1000.0, **params
    )


@pytest.mark.parametrize("kwargs", [
    {"x_translation": 0}, {"x_translation": 100},
    {"xy_translation": (0, 0)}, {"xy_translation": (0, 100)},
])
def test_isosceles_rejects_horizontal_translation_options(nbapp, kwargs):
    with pytest.raises(ValueError, match="only y_translation"):
        build_isosceles(nbapp, **kwargs)


@pytest.mark.parametrize("width,height", [(600.0, 400.0), (1000.0, 150.0)])
@pytest.mark.parametrize("y_translation", [0.0, 125.0, -175.0])
def test_isosceles_converted_mesh_is_symmetric_and_conforming(
    nbapp, y_translation, width, height
):
    structure = build_isosceles(
        nbapp, base_width=width, peak_height=height, y_translation=y_translation
    )
    assert structure.translation == (0.0, y_translation)
    mail = MailData(structure.mesh_mail_fname)
    coords = np.column_stack((mail.v_x, mail.v_y))
    triangles = mail.v_elts[:, :6] - 1
    materials_by_triangle = mail.v_elts[:, 6]
    assert set(materials_by_triangle) == {1, 2}
    assert set(mail.v_node_physindex) == {0, 1, 2, 3, 4}

    mirrored_coords = coords.copy()
    mirrored_coords[:, 0] *= -1
    distances, mirrored_nodes = cKDTree(coords).query(mirrored_coords)
    assert np.all(distances < 1e-10)
    assert len(set(mirrored_nodes)) == len(coords)
    elements = Counter(
        (material, tuple(sorted(nodes)))
        for nodes, material in zip(triangles, materials_by_triangle)
    )
    reflected = Counter(
        (material, tuple(sorted(mirrored_nodes[nodes])))
        for nodes, material in zip(triangles, materials_by_triangle)
    )
    assert elements == reflected

    vertices = coords[triangles[:, :3]]
    edges = vertices[:, 1:] - vertices[:, :1]
    signed_area = edges[:, 0, 0] * edges[:, 1, 1] - edges[:, 0, 1] * edges[:, 1, 0]
    assert np.all(signed_area > 0)
    np.testing.assert_allclose(
        signed_area[materials_by_triangle == 2].sum() / 2,
        width * height / (2 * 1500.0**2), rtol=1e-10,
    )
    core_nodes = np.unique(triangles[materials_by_triangle == 2])
    np.testing.assert_allclose(
        mesh_bounds(coords[core_nodes]),
        [[-width / 3000.0, (-height / 2 + y_translation) / 1500.0],
         [width / 3000.0, (height / 2 + y_translation) / 1500.0]],
        rtol=0, atol=1e-10,
    )
    for boundary, axis, value in (
        (1, 1, (500.0 + y_translation) / 1500.0),
        (2, 0, 0.5),
        (3, 1, (-500.0 + y_translation) / 1500.0),
        (4, 0, -0.5),
    ):
        np.testing.assert_allclose(
            coords[mail.v_node_physindex == boundary, axis], value, atol=1e-10
        )
    for midpoint, (first, second) in enumerate(((0, 1), (1, 2), (2, 0)), start=3):
        np.testing.assert_allclose(
            coords[triangles[:, midpoint]],
            (coords[triangles[:, first]] + coords[triangles[:, second]]) / 2,
            rtol=0, atol=1e-12,
        )

    seam_edges = Counter()
    for nodes in triangles:
        for first, second in ((0, 1), (1, 2), (2, 0)):
            edge = nodes[[first, second]]
            if np.all(np.abs(coords[edge, 0]) < 1e-12):
                seam_edges[tuple(sorted(edge))] += 1
    assert seam_edges
    assert set(seam_edges.values()) == {2}
    np.testing.assert_allclose(
        mesh_bounds(coords)[:, 1],
        np.array([-500.0, 500.0]) / 1500.0 + y_translation / 1500.0,
        atol=1e-12,
    )


@pytest.mark.parametrize("width,height", [(0, 400), (1500, 400), (600, 0), (600, 1000)])
def test_isosceles_rejects_degenerate_dimensions(width, height):
    from numbat.mesh.builtin import VerticalIsoscelesTriangle

    geom = VerticalIsoscelesTriangle(
        {"domain_x": 1500, "domain_y": 1000, "base_width": width, "peak_height": height},
        {},
    )
    geom.init_geometry()
    assert not geom.check_dimensions()[0]


def test_isosceles_draws_translated_outline(nbapp):
    structure = build_isosceles(nbapp, y_translation=125.0)
    ax = Figure().subplots()
    structure.wg_geom.draw_mpl_frame(
        ax, {"edgecolor": "black", "linewidth": 1}, delta_xy=(0, 0.125)
    )
    np.testing.assert_allclose(
        ax.patches[0].get_xy()[:3],
        [[-0.3, -0.075], [0, 0.325], [0.3, -0.075]],
        atol=1e-12,
    )


def test_isosceles_mesh_supports_em_and_ac_solvers(nbapp):
    structure = build_isosceles(nbapp, y_translation=100.0)
    em = structure.calc_EM_modes(20, wl_um=1.55, n_eff=3.38)
    ac = structure.calc_AC_modes(20, q_AC=1e7, EM_sim=em, shift_Hz=10e9)
    assert np.all(np.isfinite(em.neff_all()))
    assert np.all(np.isfinite(ac.nu_AC_all()))


@pytest.mark.parametrize(
    "shape,parameters",
    [
        ("circular", {"inc_a_x": 300.0, "inc_a_y": 280.0}),
        ("onion1", {"inc_a_x": 300.0}),
        ("slot", {
            "rib_w": 150.0, "rib_h": 100.0, "slab_w": 800.0,
            "slab_h": 100.0, "slot_w": 80.0,
        }),
        ("rounded_wedge3", {
            "rad_wg": 500.0, "rad_tip": 10.0, "alpha_tip": 0.2,
            "gap_g": 20.0, "bowlen_l": 100.0, "rad_corner": 5.0,
        }),
        ("elliptical_rod", {"inc_a_x": 300.0, "inc_a_y": 280.0}),
    ],
)
def test_translation_preserves_geometry_and_material_regions(
    nbapp, monkeypatch, shape, parameters
):
    if shape == "elliptical_rod":
        monkeypatch.syspath_prepend(
            str(Path(__file__).resolve().parents[1] / "examples" / "user_waveguides")
        )
        from elliptical_rod import EllipticalRod

        monkeypatch.setattr(
            templates, "g_waveguide_templates",
            [*templates.g_waveguide_templates, {
                "inc_shape": shape, "wg_template_cls": EllipticalRod,
            }],
        )

    silicon = materials.make_material("Si_2016_Smith")
    args = {
        "domain_x": 2000.0, "domain_y": 1600.0,
        "material_bkg": materials.make_material("Vacuum"),
        "material_a": silicon, "material_b": silicon, "material_c": silicon,
        "lc_bkg": 0.15, "lc_refine_1": 2.0, "lc_refine_2": 2.0,
        **parameters,
    }
    original = nbapp.make_structure(shape, **args)
    shifted = nbapp.make_structure(shape, xy_translation=(300.0, -150.0), **args)

    def region_bounds(wguide):
        coords, triangles, _ = read_msh2_mesh(
            Path(wguide.mesh_mail_fname).with_suffix(".msh")
        )
        result = {}
        for nodes, material in triangles:
            result.setdefault(material, set()).update(nodes)
        return {
            material: mesh_bounds(coords[sorted(nodes)])
            for material, nodes in result.items()
        }

    original_regions, shifted_regions = region_bounds(original), region_bounds(shifted)
    assert original_regions.keys() == shifted_regions.keys()
    for material in original_regions:
        np.testing.assert_allclose(
            shifted_regions[material] - original_regions[material],
            np.tile((0.15, -0.075), (2, 1)), atol=1e-10,
        )

    styles = {"edgecolor": "black", "linewidth": 1}
    original_axis, shifted_axis = Figure().subplots(), Figure().subplots()
    original.wg_geom.draw_mpl_frame(original_axis, styles)
    shifted.wg_geom.draw_mpl_frame(shifted_axis, styles, (0.3, -0.15))
    if not original_axis.patches and not original_axis.lines:
        assert not shifted_axis.patches and not shifted_axis.lines
        return
    np.testing.assert_allclose(
        shifted_axis.dataLim.extents - original_axis.dataLim.extents,
        (0.3, -0.15, 0.3, -0.15),
        atol=1e-12,
    )


def test_translated_mesh_reaches_em_and_both_ac_paths(nbapp, tmp_path, monkeypatch):
    structure = build_rectangular(nbapp, xy_translation=(200.0, -100.0))

    em = structure.calc_EM_modes(20, wl_um=1.55, n_eff=3.38)
    em_ac = ACSimulation(structure, q_AC=1e7, simres_EM=em, shift_Hz=10e9)
    direct_ac = ACSimulation(structure, q_AC=1e7, shift_Hz=10e9)
    direct_mesh, em_mesh = direct_ac.fem_mesh, em_ac.fem_mesh
    np.testing.assert_allclose(
        direct_mesh.node_coordinates, em_mesh.node_coordinates, rtol=1e-12, atol=1e-18
    )
    np.testing.assert_allclose(
        direct_mesh.get_xy_limits(), (50e-9, 350e-9, -240e-9, 40e-9),
        rtol=1e-12, atol=1e-18,
    )
    np.testing.assert_array_equal(
        direct_mesh.element_node_connectivity, em_mesh.element_node_connectivity
    )
    np.testing.assert_array_equal(direct_mesh.element_materials, em_mesh.element_materials)
    assert direct_mesh.element_convert_table == em_mesh.element_convert_table

    em_ac.do_main_eigensolve(None)
    direct_ac.do_main_eigensolve(None)
    np.testing.assert_allclose(
        np.sort(np.real(em_ac.eigs_nu)), np.sort(np.real(direct_ac.eigs_nu)),
        rtol=1e-9, atol=1e-3,
    )

    direct_ac.calc_field_energies()
    direct_ac.make_result()
    prefix = str(tmp_path / "translated_ac")
    direct_ac.save_simulation(prefix)
    restored = Simulation.load_simulation(prefix)
    assert restored.structure.translation == (200.0, -100.0)
    np.testing.assert_allclose(restored.fem_mesh.get_xy_limits(), direct_mesh.get_xy_limits())

    profile = structure.get_structure_plotter_refractive_index(n_points=31)
    profile_limits = profile.fem_mesh.get_xy_limits()
    np.testing.assert_allclose(
        [profile.v_x[0], profile.v_x[-1], profile.v_y[0], profile.v_y[-1]],
        profile_limits,
    )
    profile_files = profile.make_plot_2D(
        str(tmp_path / "translated-refractive-index")
    )
    assert profile_files and all(Path(filename).is_file() for filename in profile_files)

    monkeypatch.chdir(tmp_path)
    mesh_plot_files = structure.plot_mesh("translated-mesh", keep_singles=True)
    assert len(mesh_plot_files) == 3
    assert all(Path(filename).is_file() for filename in mesh_plot_files)

    gain = sbsgain.get_gains_and_qs(
        em, em, direct_ac.get_sim_result(), 1e7, fixed_Q=1000
    )
    total_gain = gain.gain_total_all()
    assert np.all(np.isfinite(total_gain))
    assert np.any(np.abs(total_gain) > 0)

    for mode, is_strain in (
        (em.get_mode(0), False), (direct_ac.get_sim_result().get_mode(0), True)
    ):
        ax = Figure().subplots()
        params = PlotParams2D()
        params["colorbar"] = False
        params["logamp"] = False
        if is_strain:
            mode.plot_strain(comps="xx", ax=ax, n_pts=31, plot_params=params)
            coordinates, fields = mode._sample_strain_2d(31)
            ix, iy = len(coordinates["v_x"]) // 2, len(coordinates["v_y"]) // 2
            point = np.array([[
                coordinates["v_x"][ix] * 1e-6,
                coordinates["v_y"][iy] * 1e-6,
            ]])
            native = strain_sampling.calculate_mode_strain(mode.sim_result, mode.mode_num)
            expected = strain_sampling.sample_native_strain(native, point)[0, 0].real
            assert np.isfinite(expected)
            np.testing.assert_allclose(fields["Sxxr"][ix, iy], expected)
        else:
            mode.plot_mode(comps="x", ax=ax, n_pts=31, plot_params=params)
        patch = ax.patches[-1]
        vertices = ax.transData.inverted().transform(
            patch.get_transform().transform([[0, 0], [1, 1]])
        )
        np.testing.assert_allclose(
            vertices, [[0.05, -0.24], [0.35, 0.04]], atol=1e-12
        )
