"""Staggered instability on the even, rotation-broken Hartree solution."""
import argparse

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigs

from branch_response import Broken
from finite import Circular


def start_direction():
    symmetric = Circular(10, 3, 'geometric')
    density, mu, _, _, _ = symmetric.solve(0.093, 2e-6, tol=5e-10)
    _, _, mode = symmetric.feedback(2)
    reference = np.empty(symmetric.orb.size)
    reference[symmetric.orb] = density
    phase = np.exp(2j * np.pi * 2 * np.arange(10) / 10)
    normalized = mode / mode[np.argmax(abs(mode))]
    direction = np.empty_like(reference)
    direction[symmetric.orb] = np.real(phase[:, None] * normalized)
    return reference, mu, direction


def angular_gain(model, coupling, density):
    """Rotation of the even pattern about a reflection-symmetric orientation."""
    adjacency = model.gr.adjacency
    model.diag(coupling * (adjacency @ density))

    def project(vector):
        half_even = (vector + vector[model.rot]) / 2
        return (half_even - half_even[model.mir]) / 2

    def transform(vector):
        perturbation = adjacency @ project(vector)
        amplitude = np.max(abs(perturbation))
        if amplitude < 1e-14:
            return np.zeros_like(vector)
        scale = model.step / amplitude
        updated = model.density(model.v + scale * perturbation, model.mu)
        return project(updated) * (coupling / scale)

    rotation = np.zeros(model.n)
    orbit = density[model.orb]
    rotation[model.orb] = np.roll(orbit, 1, axis=0) - np.roll(orbit, -1, axis=0)
    operator = LinearOperator((model.n, model.n), matvec=transform, dtype=float)
    eigenvalue = eigs(operator, k=1, which='LR', v0=project(rotation),
                      ncv=10, tol=2e-10, return_eigenvectors=False)[0]
    return eigenvalue.real


def run(orientation, step, check_orientation):
    model = Broken(step=step)
    density, model.mu, drive = start_direction()
    drive = model.even(drive)
    drive *= orientation / np.max(abs(drive))
    # Lower the seed to zero before any response is measured.
    for source in [0.02, 0.004, 0.0006, 0.00006]:
        density = model.cont(0.093, density, source, drive, eps=2e-10)

    for coupling in [0.093, 0.094, 0.095, 0.096, 0.097, 0.098]:
        density = model.cont(coupling, density, eps=2e-10)
        if coupling == 0.093 and check_orientation:
            print(f'Orientation-mode gain at V/t = 0.093: '
                  f'{angular_gain(model, coupling, density):.9f}', flush=True)

    cache = {0.098: density}

    def residual(coupling):
        nearest = min(cache, key=lambda old: abs(coupling - old))
        density = model.cont(coupling, cache[nearest], eps=1e-12)
        cache[coupling] = density
        return model.gain(coupling, density) - 1

    for coupling in [0.0982, 0.09831, 0.09835, 0.09839, 0.09841]:
        residual(coupling)
    critical = brentq(residual, 0.09835, 0.09841, xtol=5e-11)
    print(f'V_staggered/t = {critical:.9f}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--orientation', type=int, choices=(-1, 1), default=-1)
    parser.add_argument('--step', type=float, default=3e-8,
                        help='maximum potential perturbation for the charge response, in units of t')
    parser.add_argument('--check-orientation', action='store_true',
                        help='also test the angular stability of the selected pattern')
    arguments = parser.parse_args()
    run(arguments.orientation, arguments.step, arguments.check_orientation)
