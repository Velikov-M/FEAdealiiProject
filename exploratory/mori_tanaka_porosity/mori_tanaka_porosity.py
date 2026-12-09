#!/usr/bin/env python3
"""Exploratory Mori--Tanaka estimates for spherical and oblate pores.

The matrix is the isotropic projection of the ten-seed, fixed-damage crystallite
result from 2026-11-26. This is not part of the production constitutive model.
"""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

OUTPUT_DIR = Path(__file__).resolve().parent
K_MATRIX = 164.65439112381603
G_MATRIX = 127.4156537962366
E_MATRIX = 9.0 * K_MATRIX * G_MATRIX / (3.0 * K_MATRIX + G_MATRIX)
NU_MATRIX = (3.0 * K_MATRIX - 2.0 * G_MATRIX) / (
    2.0 * (3.0 * K_MATRIX + G_MATRIX)
)
ASPECT_RATIOS = [1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01]
POROSITIES = [0.25, 0.30]


def isotropic_kelvin_stiffness(bulk_modulus, shear_modulus):
    lame = bulk_modulus - 2.0 * shear_modulus / 3.0
    stiffness = np.zeros((6, 6))
    stiffness[:3, :3] = lame
    stiffness[np.diag_indices(3)] = lame + 2.0 * shear_modulus
    stiffness[3:, 3:] = 2.0 * shear_modulus * np.eye(3)
    return stiffness


C_MATRIX = isotropic_kelvin_stiffness(K_MATRIX, G_MATRIX)


def radial_integral(order):
    """Return I_order for semi-axes a=b=1 and c=aspect."""

    def integrand(s, aspect):
        delta = np.sqrt((s + 1.0) ** 2 * (s + aspect**2))
        denominator = delta
        for index in order:
            denominator *= s + (aspect**2 if index == 3 else 1.0)
        return 2.0 * np.pi * aspect / denominator

    return integrand


def oblate_integrals(aspect):
    values = {}
    for order in [(1,), (3,), (1, 1), (1, 3), (3, 3)]:
        value, error = quad(
            radial_integral(order),
            0.0,
            np.inf,
            args=(aspect,),
            epsabs=2.0e-12,
            epsrel=2.0e-12,
            limit=500,
        )
        values[order] = value
        if error > 2.0e-8 * max(1.0, abs(value)):
            raise RuntimeError(f"Insufficient integral accuracy for I{order}: {error}")

    i1, i3 = values[(1,)], values[(3,)]
    i11, i13, i33 = values[(1, 1)], values[(1, 3)], values[(3, 3)]
    identities = {
        "I1+I2+I3": 2.0 * i1 + i3 - 4.0 * np.pi,
        "3I11+I12+I13": 4.0 * i11 + i13 - 4.0 * np.pi,
        "3I33+I31+I32": 3.0 * i33 + 2.0 * i13 - 4.0 * np.pi / aspect**2,
        "I13_difference": (1.0 - aspect**2) * i13 - (i3 - i1)
        if aspect != 1.0
        else 0.0,
    }
    if max(abs(value) for value in identities.values()) > 2.0e-8:
        raise RuntimeError(f"Elliptic-integral identity failure: {identities}")
    return values, identities


def closed_form_i1(aspect):
    if aspect == 1.0:
        return 4.0 * np.pi / 3.0
    return (
        2.0
        * np.pi
        * aspect
        * (np.arccos(aspect) - aspect * np.sqrt(1.0 - aspect**2))
        / (1.0 - aspect**2) ** 1.5
    )


def oblate_eshelby_kelvin(aspect):
    """Eshelby tensor using the standard I integrals for an isotropic matrix.

    Source of the component formulas: C. Weinberger and W. Cai, ME340B Lecture
    Note 2, https://micro.stanford.edu/~caiwei/me340b/content/me340b-lecture02-v03.pdf
    Kelvin shear entries are twice the corresponding tensor shear components.
    """

    values, identities = oblate_integrals(aspect)
    i1, i3 = values[(1,)], values[(3,)]
    i11, i13, i33 = values[(1, 1)], values[(1, 3)], values[(3, 3)]
    nu = NU_MATRIX
    normal_factor = 1.0 / (8.0 * np.pi * (1.0 - nu))
    shear_factor = 1.0 / (16.0 * np.pi * (1.0 - nu))
    coupling = 1.0 - 2.0 * nu

    stiffness = np.zeros((6, 6))
    stiffness[0, 0] = stiffness[1, 1] = normal_factor * (
        3.0 * i11 + coupling * i1
    )
    stiffness[2, 2] = normal_factor * (3.0 * aspect**2 * i33 + coupling * i3)
    stiffness[0, 1] = stiffness[1, 0] = normal_factor * (i11 - coupling * i1)
    stiffness[0, 2] = stiffness[1, 2] = normal_factor * (
        aspect**2 * i13 - coupling * i1
    )
    stiffness[2, 0] = stiffness[2, 1] = normal_factor * (i13 - coupling * i3)
    stiffness[3, 3] = stiffness[4, 4] = 2.0 * shear_factor * (
        (1.0 + aspect**2) * i13 + coupling * (i1 + i3)
    )
    stiffness[5, 5] = 2.0 * shear_factor * (2.0 * i11 + coupling * 2.0 * i1)
    return stiffness, identities


def orientation_average(concentration):
    """Isotropic rotational projection of a minor-symmetric Kelvin operator."""

    hydrostatic = np.sum(concentration[:3, :3]) / 9.0
    deviatoric = (np.trace(concentration) - 3.0 * hydrostatic) / 5.0
    average = np.zeros((6, 6))
    average[:3, :3] = hydrostatic - deviatoric / 3.0
    average[np.diag_indices(3)] = hydrostatic + 2.0 * deviatoric / 3.0
    average[3:, 3:] = deviatoric * np.eye(3)
    return average


def mori_tanaka(eshelby, porosity, random_orientations):
    concentration = np.linalg.inv(np.eye(6) - eshelby)
    if random_orientations:
        concentration = orientation_average(concentration)
    mean_strain = (1.0 - porosity) * np.eye(6) + porosity * concentration
    effective = (1.0 - porosity) * C_MATRIX @ np.linalg.inv(mean_strain)
    if np.linalg.norm(effective - effective.T) > 2.0e-9 * np.linalg.norm(effective):
        raise RuntimeError("Effective stiffness lost symmetry")
    return 0.5 * (effective + effective.T)


def moduli(effective):
    compliance = np.linalg.inv(effective)
    directional = [1.0 / compliance[index, index] for index in range(3)]
    bulk = np.sum(effective[:3, :3]) / 9.0
    shear = (np.trace(effective) - 3.0 * bulk) / 10.0
    young = 9.0 * bulk * shear / (3.0 * bulk + shear)
    poisson = (3.0 * bulk - 2.0 * shear) / (2.0 * (3.0 * bulk + shear))
    return directional, bulk, shear, young, poisson


def spherical_reference(porosity):
    """Closed-form spherical-pore Mori--Tanaka bulk and shear moduli."""

    bulk = 4.0 * K_MATRIX * G_MATRIX * (1.0 - porosity) / (
        4.0 * G_MATRIX + 3.0 * porosity * K_MATRIX
    )
    shear = G_MATRIX * (1.0 - porosity) / (
        1.0
        + porosity
        * 6.0
        * (K_MATRIX + 2.0 * G_MATRIX)
        / (9.0 * K_MATRIX + 8.0 * G_MATRIX)
    )
    return bulk, shear


def validate_sphere(eshelby):
    alpha = (1.0 + NU_MATRIX) / (3.0 * (1.0 - NU_MATRIX))
    beta = 2.0 * (4.0 - 5.0 * NU_MATRIX) / (15.0 * (1.0 - NU_MATRIX))
    expected = np.zeros((6, 6))
    expected[:3, :3] = (alpha - beta) / 3.0
    expected[np.diag_indices(3)] = (alpha + 2.0 * beta) / 3.0
    expected[3:, 3:] = beta * np.eye(3)
    component_error = np.max(np.abs(eshelby - expected))
    if component_error > 2.0e-10:
        raise RuntimeError(f"Spherical Eshelby check failed: {component_error}")

    errors = {}
    for porosity in POROSITIES:
        effective = mori_tanaka(eshelby, porosity, False)
        _, bulk, shear, _, _ = moduli(effective)
        reference_bulk, reference_shear = spherical_reference(porosity)
        errors[str(porosity)] = {
            "bulk_GPa": bulk - reference_bulk,
            "shear_GPa": shear - reference_shear,
        }
        if max(abs(bulk - reference_bulk), abs(shear - reference_shear)) > 2.0e-9:
            raise RuntimeError(f"Spherical Mori--Tanaka check failed: {errors}")
    return component_error, errors


def main():
    sphere, sphere_identities = oblate_eshelby_kelvin(1.0)
    sphere_component_error, sphere_modulus_errors = validate_sphere(sphere)
    eshelby_tensors = {aspect: oblate_eshelby_kelvin(aspect)[0] for aspect in ASPECT_RATIOS}
    identity_errors = {
        str(aspect): oblate_integrals(aspect)[1] for aspect in ASPECT_RATIOS
    }
    identity_errors["1.0"] = sphere_identities

    rows = []
    tensors = []
    for aspect in ASPECT_RATIOS:
        for porosity in POROSITIES:
            for distribution in ["aligned", "random"]:
                effective = mori_tanaka(
                    eshelby_tensors[aspect], porosity, distribution == "random"
                )
                directional, bulk, shear, young, poisson = moduli(effective)
                minimum_eigenvalue = float(np.linalg.eigvalsh(effective)[0])
                if minimum_eigenvalue <= 0.0:
                    raise RuntimeError("Non-positive effective stiffness")
                row = {
                    "distribution": distribution,
                    "aspect_c_over_a": aspect,
                    "porosity": porosity,
                    "crack_density_3f_over_4pi_aspect": 3.0
                    * porosity
                    / (4.0 * np.pi * aspect),
                    "Ex_GPa": directional[0],
                    "Ey_GPa": directional[1],
                    "Ez_GPa": directional[2],
                    "isotropic_projection_K_GPa": bulk,
                    "isotropic_projection_G_GPa": shear,
                    "isotropic_projection_E_GPa": young,
                    "isotropic_projection_nu": poisson,
                    "minimum_Kelvin_eigenvalue_GPa": minimum_eigenvalue,
                }
                rows.append(row)
                tensors.append({**row, "kelvin_stiffness_GPa": effective.tolist()})

    roots = {}
    for porosity in POROSITIES:
        def residual(aspect):
            eshelby = oblate_eshelby_kelvin(aspect)[0]
            effective = mori_tanaka(eshelby, porosity, True)
            return moduli(effective)[3] - 70.0

        def aligned_residual(aspect):
            eshelby = oblate_eshelby_kelvin(aspect)[0]
            effective = mori_tanaka(eshelby, porosity, False)
            return moduli(effective)[0][2] - 70.0

        root = brentq(residual, 0.02, 0.1, xtol=1.0e-12, rtol=1.0e-12)
        aligned_root = brentq(
            aligned_residual, 0.1, 0.3, xtol=1.0e-12, rtol=1.0e-12
        )
        roots[str(porosity)] = {
            "aspect_for_random_E_70_GPa": root,
            "corresponding_crack_density": 3.0 * porosity / (4.0 * np.pi * root),
            "aspect_for_aligned_Ez_70_GPa": aligned_root,
            "aligned_Ex_at_Ez_70_GPa": moduli(
                mori_tanaka(oblate_eshelby_kelvin(aligned_root)[0], porosity, False)
            )[0][0],
        }

    sphere_porosity_at_70 = brentq(
        lambda porosity: (
            9.0
            * spherical_reference(porosity)[0]
            * spherical_reference(porosity)[1]
            / (
                3.0 * spherical_reference(porosity)[0]
                + spherical_reference(porosity)[1]
            )
            - 70.0
        ),
        0.3,
        0.9,
    )
    closed_form_i1_errors = {
        str(aspect): oblate_integrals(aspect)[0][(1,)] - closed_form_i1(aspect)
        for aspect in ASPECT_RATIOS
    }
    thin_limit_ratios = {
        str(aspect): oblate_integrals(aspect)[0][(1,)] / (np.pi**2 * aspect)
        for aspect in [0.02, 0.01]
    }

    with (OUTPUT_DIR / "mori_tanaka_results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    metadata = {
        "description": "Exploratory spherical/oblate-pore Mori--Tanaka calculation; not production model output.",
        "matrix_source": "Ten-seed fixed-damage study, docs/studies.md, 2026-11-26; mean isotropic projection.",
        "matrix": {
            "K_GPa": K_MATRIX,
            "G_GPa": G_MATRIX,
            "E_GPa": E_MATRIX,
            "nu": NU_MATRIX,
        },
        "assumptions": [
            "Isotropic linear-elastic matrix with traction-free ellipsoidal voids.",
            "Aligned pores have their short axis along global z; aligned cases have Ex=Ey.",
            "Random cases orient-average the dilute void strain-concentration tensor before Mori--Tanaka averaging.",
            "Aspect ratio c/a uses equal in-plane semi-axes a=b.",
            "Crack density is 3*f/(4*pi*(c/a)) for oblate spheroids.",
            "Stiffness matrices use Kelvin component order xx,yy,zz,yz,xz,xy and units GPa.",
        ],
        "formula_source": "https://micro.stanford.edu/~caiwei/me340b/content/me340b-lecture02-v03.pdf",
        "validation": {
            "maximum_spherical_Eshelby_component_error": sphere_component_error,
            "spherical_closed_form_modulus_errors_GPa": sphere_modulus_errors,
            "elliptic_integral_identity_residuals": identity_errors,
            "closed_form_I1_errors": closed_form_i1_errors,
            "thin_limit_I1_over_pi_squared_aspect": thin_limit_ratios,
            "thin_limit_expected_value": 1.0,
        },
        "spherical_porosity_at_E_70_GPa": sphere_porosity_at_70,
        "roots": roots,
        "cases": tensors,
    }
    with (OUTPUT_DIR / "mori_tanaka_results.json").open("w") as stream:
        json.dump(metadata, stream, indent=2)
        stream.write("\n")

    print("distribution aspect porosity Ex=Ey Ez E_iso nu min_eigenvalue [GPa]")
    for row in rows:
        print(
            f"{row['distribution']:11s} {row['aspect_c_over_a']:5g} "
            f"{row['porosity']:.2f} {row['Ex_GPa']:9.3f} {row['Ez_GPa']:9.3f} "
            f"{row['isotropic_projection_E_GPa']:9.3f} "
            f"{row['isotropic_projection_nu']:8.4f} "
            f"{row['minimum_Kelvin_eigenvalue_GPa']:9.3f}"
        )
    print(json.dumps(roots, indent=2))


if __name__ == "__main__":
    main()
