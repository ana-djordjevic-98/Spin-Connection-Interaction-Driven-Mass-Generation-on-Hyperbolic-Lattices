# Critical repulsion for a staggered sublattice imbalance

This source package calculates the CDW critical repulsion for geometric hopping on
the open 2,880-site {10,3} lattice. It uses zero-temperature, spin-symmetric Hartree theory
for the interaction V times the sum of n_i n_j over undirected nearest-neighbor bonds.
The on-site potential is V A n and one chemical potential fixes the average occupation
at one electron per site. All energies below are in units of t.

## Run

From the extracted directory, install NumPy and SciPy, then run the driver:

```sh
python -m pip install -r requirements.txt
python critical_coupling.py
```

The self-consistency solver uses Python and a small C++17 routine to calculate site densities.
It compiles this routine on the first run. Put a C++17 compiler on your PATH, or set
CXX to its executable. Linux with GCC was tested. The loader also selects compiler flags for
macOS and Windows (with Visual Studio, use the Developer Command Prompt). The extracted folder
must be writable for the first build. The driver uses one BLAS thread by default; set
CDW_THREADS to change this.

## Energy crossing

The order parameter is the spin-summed sublattice imbalance,
`delta_CDW = sum_i eta_i (n_i - 1) / N`, with eta = +1 on A and -1 on B.
The driver solves two self-consistent states at each trial coupling. One has charge
modulation within each sublattice and equal total sublattice occupations. The
other has nonzero delta_CDW. The field used to select each state is removed
before either energy is evaluated. At half filling the total energy is

    E_H = 2 sum_(lowest N/2 one-spin levels) epsilon_a - V n^T A n / 2.

It solves for the zero of E_staggered − E_zero-imbalance within the sign-changing
bracket [0.09835, 0.09838]. It builds the lattice and regenerates the densities
from scratch. The saved profiles serve as an independent, faster check.

Expected crossing: **V*/t ≈ 0.09835215**. The CDW imbalance on the staggered branch
is approximately 0.0002043 there. At three decimals the entry is **0.098**.
The differences in total energy for the whole lattice are approximately +6.0e-10 t
at V/t = 0.09835 and −6.5e-9 t at 0.09838. The last digits of the root can vary
with the eigensolver. At the crossing the residual energy difference is of order
1e-11 t or smaller. Paired occupied-level differences avoid subtracting two extensive totals.

The output files are `results/energy_scan.csv` (trial couplings, both order parameters,
energy differences, and self-consistency residuals) and `results/critical_densities.npz`
(the two converged site densities, sublattice signs, and diagnostics). Use `--output DIR`
to change the location.

## Eq. (S28)

```sh
python critical_coupling.py --s28
```

This follows the zero-imbalance solution after its charge density has broken the tenfold
rotation symmetry. It finds where a neutral mode carrying a net sublattice imbalance
first has unit feedback. Expected result: **V/t ≈ 0.09839841**. This is the limit of local
stability. The Hartree energy crossing occurs slightly earlier.

## Quick check using the supplied profiles

```sh
python check_energies.py
```

Only Python, NumPy and SciPy are needed for this check. It rebuilds the hopping matrix
and evaluates the occupied one-particle levels and Hartree energies using the three
pairs of saved densities in `profiles/`. To check a new solution, pass the path to its
NPZ file instead. To solve for only one pair of densities, run e.g.
`python recompute_coexistence.py 0.09835 --output new_profiles.npz`.

## Other rows of Table S4

The remaining seven rows and the fully rotation-symmetric reference calculation use the site-resolved kernels in `table_S4/symmetric_response/`. Its README gives the commands for each size and hopping prescription. `table_S4/results.csv` lists the eight sublattice-imbalance critical couplings.
