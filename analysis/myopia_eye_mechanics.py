"""Simulate measured choroid thickening in a meridian of the Feel++ human eye."""

import argparse
from pathlib import Path

import gmsh
import numpy as np
from skfem import Basis, BilinearForm, ElementTriP2, ElementVector, FacetBasis, LinearForm, MeshTri
from skfem import asm, condense, solve


# Gmsh volume order for the pinned Feel++ Eye.step. Lamé constants in MPa
# from Table 3 of Sala et al., DOI 10.1002/cnm.3791.
TISSUES = {6: (16.216, 0.676), 7: (4.86, 0.203), 8: (1.62, 0.067)}
CAP_RADIUS_MM = 4.0


def posterior_mesh(path, spacing):
    """Mesh a temporal meridian from the original micron-scale CAD geometry."""
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("posterior eye")
        solids = gmsh.model.occ.importShapes(path)
        if len(solids) != 10:
            raise ValueError("Unexpected Feel++ STEP geometry")
        sections = []
        for tissue in TISSUES:
            plane = gmsh.model.occ.addRectangle(9000, 0, 0, 4100, 1000 * CAP_RADIUS_MM)
            faces, _ = gmsh.model.occ.intersect([(2, plane)], [(3, tissue)], removeTool=False)
            if len(faces) != 1 or faces[0][0] != 2:
                raise ValueError("Expected one posterior section per tissue")
            sections.extend(faces)
        gmsh.model.occ.remove(solids, recursive=True)
        _, groups = gmsh.model.occ.fragment(sections[:1], sections[1:])
        gmsh.model.occ.synchronize()
        faces = [group[0][1] for group in groups if len(group) == 1 and group[0][0] == 2]
        if len(faces) != len(TISSUES):
            raise ValueError("Posterior tissue sections did not form a conforming mesh")

        outer = []
        for dim, edge in gmsh.model.getBoundary([(2, faces[0])], oriented=False):
            bounds = gmsh.model.getBoundingBox(dim, edge)
            if abs(bounds[3] - 12500) < 0.01 and bounds[4] - bounds[1] > 3900:
                outer.append(edge)
        if len(outer) != 1:
            raise ValueError("Could not locate the posterior outer sclera")

        gmsh.option.setNumber("Mesh.MeshSizeMin", 1000 * spacing / 2)
        gmsh.option.setNumber("Mesh.MeshSizeMax", 1000 * spacing)
        gmsh.model.mesh.generate(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        order = np.argsort(tags)
        sorted_tags = tags[order]
        x, y, _ = xyz.reshape(-1, 3)[order].T
        points = np.array([y / 1000, (x - 11000) / 1000])
        triangles = []
        partitions = {}
        next_element = 0
        for tissue, face in zip(TISSUES, faces):
            _, nodes = gmsh.model.mesh.getElementsByType(2, face)
            cells = np.searchsorted(sorted_tags, nodes).reshape(-1, 3)
            triangles.extend(cells)
            partitions[tissue] = np.arange(next_element, next_element + len(cells))
            next_element += len(cells)
        wall_tags, _, _ = gmsh.model.mesh.getNodes(1, outer[0], includeBoundary=True)
        wall_nodes = np.searchsorted(sorted_tags, wall_tags)
    finally:
        gmsh.finalize()
    mesh = MeshTri(points, np.asarray(triangles).T)
    boundary = mesh.boundary_facets()
    wall = boundary[np.isin(mesh.facets[:, boundary], wall_nodes).all(axis=0)]
    if len(wall) == 0 or not np.isfinite(points).all():
        raise ValueError("Invalid meshed scleral boundary")
    return mesh, partitions, wall


def strain(u, radius):
    """Return radial, axial, hoop, and radial-axial strain."""
    return u.grad[0, 0], u.grad[1, 1], u[0] / radius, (u.grad[0, 1] + u.grad[1, 0]) / 2


@BilinearForm
def elasticity(u, v, w):
    radius = w.x[0]
    ur, uz, uh, us = strain(u, radius)
    vr, vz, vh, vs = strain(v, radius)
    return radius * (
        w.lam * (ur + uz + uh) * (vr + vz + vh)
        + 2 * w.mu * (ur * vr + uz * vz + uh * vh + 2 * us * vs)
    )


@LinearForm
def choroid_expansion(v, w):
    radius = w.x[0]
    radial, axial, hoop, _ = strain(v, radius)
    # Force equivalent to unit isotropic expansion strain; rescaled after solve.
    profile = np.exp(-0.5 * (radius / w.width) ** 2)
    return radius * profile * (3 * w.lam + 2 * w.mu) * (radial + axial + hoop)


@LinearForm
def choroid_thickness_expansion(v, w):
    """Unit expansion strain along the local shell normal only (e* = n n)."""
    radius = w.x[0]
    radial, axial, hoop, shear = strain(v, radius)
    normal_r = radius
    normal_z = w.x[1] - w.center
    length = np.sqrt(normal_r ** 2 + normal_z ** 2)
    normal_r, normal_z = normal_r / length, normal_z / length
    profile = np.exp(-0.5 * (radius / w.width) ** 2)
    # sigma* : eps(v) with sigma* = lam I + 2 mu n n for unit strain e* = n n.
    return radius * profile * (
        w.lam * (radial + axial + hoop)
        + 2 * w.mu * (normal_r ** 2 * radial + normal_z ** 2 * axial)
        + 4 * w.mu * normal_r * normal_z * shear
    )


@BilinearForm
def winkler(u, v, w):
    """Elastic foundation on the outer sclera acting on normal displacement."""
    return w.x[0] * w.k * (u[0] * w.n[0] + u[1] * w.n[1]) * (v[0] * w.n[0] + v[1] * w.n[1])


def globe_center(mesh, wall_facets):
    """Axial position of the sphere centre fitted to the outer scleral nodes."""
    r, z = mesh.p[:, np.unique(mesh.facets[:, wall_facets])]
    # r^2 + z^2 = 2 z c + (R^2 - c^2), linear in c and the constant.
    design = np.column_stack([2 * z, np.ones_like(z)])
    (center, _), *_ = np.linalg.lstsq(design, r ** 2 + z ** 2, rcond=None)
    radius = np.sqrt(r ** 2 + (z - center) ** 2)
    if radius.std() > 0.05 * radius.mean():
        raise ValueError("Outer scleral boundary is not close to spherical")
    return center


def simulate(mesh, partitions, wall_facets, thickening, patch_width_mm=np.inf,
             expansion="isotropic", foundations=()):
    """Yield (support label, retina, inner sclera, outer sclera) axial motion in µm.

    expansion: "isotropic" (original) or "thickness" (strain along shell normal only).
    foundations: Winkler stiffnesses in MPa/mm for the outer sclera, between free and fixed.
    """
    element = ElementVector(ElementTriP2())
    basis = Basis(mesh, element, intorder=5)
    stiffness = sum(
        asm(elasticity, basis.with_elements(partitions[tissue]), lam=lam, mu=mu)
        for tissue, (lam, mu) in TISSUES.items()
    )
    lam, mu = TISSUES[7]
    choroid = basis.with_elements(partitions[7])
    if expansion == "isotropic":
        load = asm(choroid_expansion, choroid, lam=lam, mu=mu, width=patch_width_mm)
    elif expansion == "thickness":
        load = asm(choroid_thickness_expansion, choroid, lam=lam, mu=mu,
                   width=patch_width_mm, center=globe_center(mesh, wall_facets))
    else:
        raise ValueError(f"Unknown expansion mode: {expansion}")
    wall_basis = FacetBasis(mesh, element, facets=wall_facets, intorder=5)
    axis = basis.get_dofs(lambda p: np.isclose(p[0], 0, atol=1e-6)).all(["u^1"])
    rim = basis.get_dofs(lambda p: np.isclose(p[0], CAP_RADIUS_MM, atol=1e-6)).all()
    rim_and_axis = np.union1d(rim, axis)
    if not axis.size or not rim.size:
        raise ValueError("Missing cap rim or symmetry axis")
    wall_dofs = basis.get_dofs(facets=wall_facets).all()
    # Axial coordinates in mm after shifting the imported meridian origin.
    interface_points = np.array([[0, 0], [0, 0.5], [0, 1.5]])
    nodes = []
    for point in interface_points:
        found = np.flatnonzero(np.isclose(mesh.p.T, point, atol=1e-6).all(axis=1))
        if len(found) != 1:
            raise ValueError("A central retinal or scleral interface node is missing")
        nodes.append(found[0])
    sample = basis.nodal_dofs[1, nodes]
    supports = [
        ("Fixed outer wall", np.union1d(rim_and_axis, wall_dofs), stiffness),
        ("Free outer wall", rim_and_axis, stiffness),
    ]
    for k in foundations:
        supports.append((f"Foundation {k:g}", rim_and_axis,
                         stiffness + asm(winkler, wall_basis, k=k)))
    for support, fixed, matrix in supports:
        displacement = solve(*condense(matrix, load, D=fixed))[sample]
        if not np.isfinite(displacement).all():
            raise ValueError("Nonfinite elastic solution")
        retina, inner_wall, outer_wall = displacement
        expansion = inner_wall - retina
        if expansion <= 0:
            raise ValueError("Choroidal expansion did not thicken the simulated layer")
        values = displacement * thickening / expansion
        assert np.isclose(values[1] - values[0], thickening)
        if support == "Fixed outer wall":
            assert np.isclose(values[2], 0)
        yield support, values


def myopic_continuous_pairs(path):
    """Return the paired optical length and choroid changes under continuous blur."""
    from myopia_defocus_benchmark import PROTOCOLS, check, load_axial_changes
    from myopia_repeatability import refractive_groups
    from myopia_wall_proxy import load_choroid_changes

    axial = load_axial_changes(path)
    check(axial)
    continuous = np.flatnonzero((PROTOCOLS == 1).all(axis=1)).item()
    choroid = load_choroid_changes(path)[:, continuous]
    paired = (refractive_groups(path) == "MYOPE") & np.isfinite(choroid)
    if not paired.any():
        raise ValueError("No paired myopic-participant measurements")
    return axial[paired, continuous, -1], choroid[paired]


def compare_workbook(path, unit_predictions):
    measured, choroid = myopic_continuous_pairs(path)
    print(f"\nMeasured mean length change: {measured.mean():+.2f} µm, {len(measured)} paired eyes")
    for support, unit_motion in unit_predictions:
        prediction = choroid * unit_motion[0]
        error = np.sqrt(np.mean((prediction - measured) ** 2))
        print(f"{support:16} predicted {prediction.mean():+.2f} µm, individual RMSE {error:.2f} µm")
    print(f"Zero-change RMSE: {np.sqrt(np.mean(measured ** 2)):.2f} µm")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry", help="Pinned Feel++ Eye.step")
    parser.add_argument("--thickening", type=float, default=9.225, help="Central thickness change in µm")
    parser.add_argument("--patch-width", type=float, action="append",
                        help="Gaussian radial width in mm, repeat to compare; uniform if omitted")
    parser.add_argument("--workbook", type=Path, help="Delshad workbook for the participant comparison")
    parser.add_argument("--expansion", action="append", choices=("isotropic", "thickness"),
                        help="Choroid expansion mode, repeat to compare; isotropic if omitted. "
                             "'thickness' expands only along the local shell normal.")
    parser.add_argument("--foundation", type=float, action="append", default=[],
                        help="Winkler stiffness in MPa/mm on the outer sclera, repeat to sweep")
    args = parser.parse_args()
    if not np.isfinite(args.thickening):
        parser.error("Thickness change must be finite")
    if args.patch_width and any(not np.isfinite(width) or width <= 0 for width in args.patch_width):
        parser.error("Patch widths must be finite and positive")
    if any(not np.isfinite(k) or k <= 0 for k in args.foundation):
        parser.error("Foundation stiffnesses must be finite and positive")
    widths = args.patch_width or [np.inf]
    expansions = args.expansion or ["isotropic"]
    print(f"Input: central choroid thickness change {args.thickening:+.3f} µm")
    print("Negative displacement is toward the front. Local motion in µm.")
    print("Foundation stiffness in MPa/mm. Mesh size (mm) | Triangles | Expansion | "
          "Patch width (mm) | Support | Retina | Inner sclera | Outer sclera")
    predictions = {}
    for spacing in (0.20, 0.10, 0.05):
        mesh, partitions, wall = posterior_mesh(args.geometry, spacing)
        for mode in expansions:
            for width in widths:
                unit_predictions = list(simulate(mesh, partitions, wall, 1.0, width,
                                                 mode, args.foundation))
                label = f"{width:g}" if np.isfinite(width) else "uniform"
                predictions[mode, width] = (f"{mode}, {label}", unit_predictions)
                for support, unit_motion in unit_predictions:
                    retina, inner, outer = args.thickening * unit_motion
                    print(f"{spacing:14.2f} | {mesh.nelements:9d} | {mode:>9} | {label:>16} | "
                          f"{support:16} | {retina:+7.2f} | {inner:+12.2f} | {outer:+12.2f}")
    if args.workbook:
        for label, unit_predictions in predictions.values():
            print(f"\nExpansion, patch width (mm): {label}")
            compare_workbook(args.workbook, unit_predictions)


if __name__ == "__main__":
    main()
