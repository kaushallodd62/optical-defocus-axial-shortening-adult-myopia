"""Check the existing eye cap under a calibrated pressure increment."""

import argparse
from pathlib import Path

import numpy as np
from skfem import Basis, ElementTriP2, ElementVector, FacetBasis, LinearForm, asm, condense, solve

from myopia_eye_mechanics import CAP_RADIUS_MM, TISSUES, elasticity, posterior_mesh

MMHG_TO_MPA = 133.322387415e-6


@LinearForm
def pressure_traction(v, w):
    """Internal pressure acts opposite to the tissue's outward normal."""
    return -w.x[0] * w.pressure * (v[0] * w.n[0] + v[1] * w.n[1])


def posterior_displacement(mesh, partitions, wall, pressure_mmhg):
    element = ElementVector(ElementTriP2())
    basis = Basis(mesh, element, intorder=5)
    stiffness = sum(
        asm(elasticity, basis.with_elements(partitions[tissue]), lam=lam, mu=mu)
        for tissue, (lam, mu) in TISSUES.items()
    )
    boundary = mesh.boundary_facets()
    retina_boundary = boundary[np.isin(mesh.f2t[0, boundary], partitions[8])]
    radii = mesh.p[0, mesh.facets[:, retina_boundary]]
    on_axis = np.isclose(radii, 0).all(axis=0)
    on_rim = np.isclose(radii, CAP_RADIUS_MM).all(axis=0)
    inner_surface = retina_boundary[~(on_axis | on_rim)]
    if not len(inner_surface):
        raise ValueError("Missing the vitreous-facing surface")
    traction_basis = FacetBasis(mesh, element, facets=inner_surface, intorder=5)
    force = asm(pressure_traction, traction_basis, pressure=pressure_mmhg * MMHG_TO_MPA)

    axis = basis.get_dofs(lambda p: np.isclose(p[0], 0, atol=1e-6)).all(["u^1"])
    rim = basis.get_dofs(lambda p: np.isclose(p[0], CAP_RADIUS_MM, atol=1e-6)).all()
    fixed = np.union1d(axis, rim)
    displacement = solve(*condense(stiffness, force, D=fixed))
    wall_nodes = np.unique(mesh.facets[:, wall])
    central_nodes = wall_nodes[np.isclose(mesh.p[0, wall_nodes], 0, atol=1e-6)]
    if len(central_nodes) != 1 or not np.isfinite(displacement).all():
        raise ValueError("Invalid central outer-wall solution")
    return float(displacement[basis.nodal_dofs[1, central_nodes[0]]] * 1000)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry", type=Path)
    args = parser.parse_args()
    print("Human cap, clamped rim and free outer wall, for a +25 mmHg increment")
    print("Mesh spacing (mm) | Central posterior outer displacement (µm)")
    for spacing in (0.20, 0.10, 0.05):
        mesh, partitions, wall = posterior_mesh(str(args.geometry), spacing)
        motion = posterior_displacement(mesh, partitions, wall, 25)
        print(f"{spacing:17.2f} | {motion:43.2f}")
        if spacing == 0.20:
            assert np.isclose(posterior_displacement(mesh, partitions, wall, 0), 0)
            assert np.isclose(posterior_displacement(mesh, partitions, wall, 12.5), motion / 2)
            assert motion > 0


if __name__ == "__main__":
    main()
