"""Compare canonical Hartree energies of two half-filled states in units of t."""
import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh
from scipy.spatial import cKDTree

from hypergraph import hypergraph, hopping


def rotation_orbits(coords, order):
    xy = lambda values: np.column_stack((values.real, values.imag))
    distances, rotated = cKDTree(xy(coords)).query(xy(coords * np.exp(2j*np.pi/order)))
    assert max(distances) < 1e-8
    sites = np.arange(len(coords))
    images = [sites]
    for _ in range(order-1):
        images.append(rotated[images[-1]])
    images = np.array(images)
    assert np.array_equal(rotated[images[-1]], sites)
    return images[:, images.min(axis=0) == sites]


class Spectrum:
    def __init__(self, lattice, hopping_matrix, rotation_order):
        self.orbits = rotation_orbits(lattice.z, rotation_order)
        rows = self.orbits[0]
        blocks = np.stack([hopping_matrix[rows][:,cols].toarray() for cols in self.orbits])
        self.blocks = np.fft.fft(blocks, axis=0)

    def occupied(self, potential):
        site = potential[self.orbits]
        if np.max(abs(site-site[0])) > 2e-9:
            raise ValueError("Density lacks the assumed rotation symmetry.")
        diagonal = np.diag_indices(len(site[0]))
        levels = []
        for block in self.blocks:
            matrix = block.copy()
            matrix[diagonal] += site.mean(axis=0)
            levels.extend(eigvalsh(matrix, driver="evd", check_finite=False))
        levels = np.sort(levels)
        return levels[:len(levels)//2]


class HartreeEnergy:
    """Canonical, spin-summed energy difference at fixed total particle number."""

    def __init__(self, lattice):
        self.adjacency = lattice.adjacency
        hopping_matrix = hopping(lattice, 'geometric')
        self.even = Spectrum(lattice, hopping_matrix, 2)
        self.staggered = Spectrum(lattice, hopping_matrix, 5)

    def difference(self, coupling, even_density, staggered_density):
        for density in (even_density, staggered_density):
            if abs(density.mean() - 1) > 1e-8:
                raise ValueError("The supplied density is not half filled.")
        a = self.even.occupied(coupling * (self.adjacency @ even_density))
        b = self.staggered.occupied(coupling * (self.adjacency @ staggered_density))
        # Paired differences preserve the small total energy difference.
        d_band = 2 * np.sum(b.astype(np.longdouble) - a, dtype=np.longdouble)
        dn = (staggered_density - even_density).astype(np.longdouble)
        density_sum = self.adjacency @ (staggered_density + even_density)
        d_interaction = (np.longdouble(coupling) / 2) * (dn @ density_sum)
        return float(d_band - d_interaction)


def main(paths):
    if not paths:
        raise SystemExit("No saved density profiles found. Pass one or more .npz files.")
    lattice = hypergraph(10, 3, 3)
    energy = HartreeEnergy(lattice)
    print("V/t             delta_even      delta_staggered   (E_staggered-E_even)/t")
    for path in paths:
        with np.load(path) as data:
            v = float(data["V_over_t"])
            even = data["n_even"]
            stag = data["n_stag"]
        delta_energy = energy.difference(v, even, stag)
        order0 = even @ lattice.eta / len(even)
        order1 = stag @ lattice.eta / len(stag)
        print(f"{v:.10f}    {order0:+.6e}   {order1:+.9e}    {delta_energy:+.6e}", flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('profiles', type=Path, nargs='*')
    args = parser.parse_args()
    main(args.profiles or sorted((Path(__file__).parent/'profiles').glob('*.npz')))
