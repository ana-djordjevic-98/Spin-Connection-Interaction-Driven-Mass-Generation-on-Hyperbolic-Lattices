"""Recompute the competing Hartree states near their energy crossing on 2,880 sites."""
import argparse
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, root

from branch_response import Broken
from run_branch import start_direction


def modulated_state(model, coupling):
    density, model.mu, direction = start_direction()
    direction = model.even(direction)
    # Pick the reflection-symmetric orientation that is stable to small rotations.
    direction *= -1 / np.max(abs(direction))
    for source in (0.02, 0.004, 0.0006, 0.00006):
        density = model.cont(0.093, density, source, direction, eps=2e-10)
    for value in (0.093, 0.094, 0.095, 0.096, 0.097, 0.098, 0.0982, 0.09831):
        density = model.cont(value, density, eps=2e-11)
    return model.cont(coupling, density, eps=2e-12)


def staggered_state(model, coupling, initial_density):
    """Continue the staggered density as a function of its conjugate field."""
    eta = model.gr.eta
    adjacency = model.gr.adjacency
    orbit = model.orb
    nsites = len(eta)
    density = initial_density.copy()
    field = 0.0
    # Put the field coordinate on the density scale for the nonlinear solver.
    field_scale = 0.05

    def fivefold_average(vector):
        averaged = np.empty_like(vector)
        for parity in (0, 1):
            sites = orbit[parity::2]
            averaged[sites] = vector[sites].mean(axis=0)
        return averaged

    def field_at(imbalance):
        nonlocal density, field

        def unpack(vector):
            projection = (eta @ vector) / nsites
            fixed_density = vector + (imbalance - projection) * eta
            return fixed_density, field_scale * projection

        def residual(vector):
            fixed_density, trial_field = unpack(vector)
            potential = coupling * (adjacency @ fixed_density) + trial_field * eta
            updated = model.diag(potential)
            return fivefold_average(updated) - fixed_density

        initial = fivefold_average(density)
        initial += eta * (field / field_scale - eta @ initial / nsites)
        solved = root(
            residual, initial, method="anderson",
            options={"fatol": 2e-12, "maxiter": 100, "line_search": None,
                     "jac_options": {"alpha": 0.7, "M": 6, "w0": 0.0001}},
        )
        error = np.max(abs(residual(solved.x)))
        if error > 2e-10:
            raise RuntimeError(f"Staggered density failed to converge: {error:.3g}")
        density, field = unpack(solved.x)
        return field

    # These values bracket the finite-imbalance, zero-field solution throughout
    # the narrow coexistence interval. A second solution has zero imbalance.
    imbalance = brentq(field_at, 0.00018, 0.000235, xtol=1e-12)
    field_at(imbalance)
    return density


def solve_states(model, coupling, nearby_density=None):
    if nearby_density is None:
        modulated = modulated_state(model, coupling)
    else:
        modulated = model.cont(coupling, nearby_density.copy(), eps=2e-12)
    staggered = staggered_state(model, coupling, modulated)
    eta = model.gr.eta
    data = {"V_over_t": coupling, "eta": eta}
    for name, density in (("even", modulated), ("stag", staggered)):
        # Test the unprojected site equations with the auxiliary field set to zero.
        updated = model.diag(coupling * (model.gr.adjacency @ density))
        error = np.max(abs(updated - density))
        imbalance = float(eta @ density / model.n)
        if error > 5e-10 or abs(density.mean() - 1) > 1e-9:
            raise RuntimeError(f"{name}: fixed-filling Hartree check failed")
        data.update({f"n_{name}": density, f"residual_{name}": error,
                     f"delta_{name}": imbalance, f"mu_{name}": model.mu,
                     f"gap_{name}": model.gap})
        print(f"{name}: imbalance={imbalance:.10g}, site residual={error:.2g}")
    if abs(data["delta_even"]) > 1e-9 or abs(data["delta_stag"]) < 1e-4:
        raise RuntimeError("The two distinct density profiles were not recovered")
    if np.max(abs(modulated[model.orb] - modulated[model.orb].mean(axis=0))) < 1e-5:
        raise RuntimeError("The modulated solution returned to the symmetric branch")
    return data


def run(coupling, output):
    data = solve_states(Broken(), coupling)
    np.savez_compressed(output, **data)
    print(f"Saved {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coupling", type=float, help="V/t, between 0.09835 and 0.09838")
    parser.add_argument("--output", type=Path, help="output NPZ path")
    args = parser.parse_args()
    if not 0.09835 <= args.coupling <= 0.09838:
        parser.error("choose a coupling between 0.09835 and 0.09838")
    destination = args.output or Path(f"coexist_profiles_{args.coupling:.9f}.npz")
    run(args.coupling, destination)
