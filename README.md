# Spin Connection Can Switch Interaction-Driven Mass Generation on Hyperbolic Lattices

Research code and selected numerical data for studying interaction-driven mass generation on finite hyperbolic lattices, including tight-binding (TB), Coulomb, and Hubbard models with and without spin connection. The repository includes MATLAB model calculations, numerical results obtained using those codes, and a Python package for charge-density-wave (CDW) critical-coupling calculations and the accompanying table data.

## Repository branches

The material is organized into the following branches. Open the relevant branch to access its files and documentation.

| Branch | Contents |
| --- | --- |
| [main](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/main) | Overview of the repository and links to the code and data branches. |
| [Functions-and-code](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Functions-and-code) | MATLAB codes for the TB, Coulomb, and Hubbard models, each with and without spin connection, together with the supporting functions and detailed README. |
| [Data](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Data) | Selected numerical data obtained using the model codes in `Functions-and-code`. |
| [Table-data-code](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Table-data-code) | The `CDW_critical_coupling` package: Python code, supporting routines, saved density profiles, and results for the CDW critical-coupling table calculations. |

## Model codes: `Functions-and-code`

The [Functions-and-code branch](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Functions-and-code) contains six main MATLAB calculations:

| Model | Without spin connection | With spin connection |
| --- | --- | --- |
| Tight binding | `spinless_TB_KPM.m` | `spin_TB_KPM.m` |
| Coulomb / CDW mean field | `Coulomb_TB_KPM.m` | `Coulomb_SpinTB_KPM.m` |
| Hubbard / antiferromagnetic (AFM) mean field | `Hubbard_KPM.m` | `HubbardSpin_KPM.m` |

The density of states (DOS) is evaluated using the kernel polynomial method (KPM). For interacting models, self-consistent mean-field densities are obtained using exact diagonalization before calculating the DOS. The branch includes the shared functions needed to load the lattice, construct the Hamiltonians, calculate densities and Chebyshev moments, save results, and analyze the obtained data.

**The MATLAB model codes are not restricted to particular values of `p`, `q`, or `g`.** Choose the desired lattice parameters and provide the corresponding `Neighbor(...).mat` and `PositionData(...).mat` input files. The interacting calculations require bipartite lattices, and the accessible sample size depends on available memory.

Lattice inputs can be generated using:

[Hyperbolic-lattice-TB-model-spin-connection](https://github.com/ana-djordjevic-98/Hyperbolic-lattice-TB-model-spin-connection)

Follow the README in `Functions-and-code` for the required filenames and variable formats, parameter settings, dependencies, execution instructions, and output conventions.

### Comparing generations at fixed lattice geometry

The parameters `{p,q}` specify the lattice geometry: `p` is the number of edges per polygon and `q` is the coordination number. **`g` counts the generations used to construct the finite lattice sample.** For fixed `p,q`, changing `g` changes the included number of sites `N`; `g` is not itself the site count.

Generate the neighbor and position inputs for each desired generation, then repeat the model calculation while keeping `p,q` fixed. The obtained DOS, CDW and AFM order parameters, and gap estimates can then be compared across different sample sizes. Results with and without spin connection can also be compared at each generation.

Use consistent hopping, interaction parameters, coupling grids, and observable-selection rules, and check numerical resolution and convergence across sizes. The `Functions-and-code` README describes the supplied comparison routines, including DOS comparisons across generations and the DOS difference induced by spin connection.

## Numerical results: `Data`

The [Data branch](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Data) contains selected data obtained using the previously described model codes. Use the lattice parameters, generation count, model, coupling, and other available metadata to identify the corresponding calculation.

To generate additional data for another lattice or generation count, use the codes and instructions in `Functions-and-code` with the appropriate lattice input files.

## Critical-coupling table: `Table-data-code`

The [Table-data-code branch](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Table-data-code) contains the `CDW_critical_coupling` package. It provides calculations of CDW critical couplings using spin-symmetric Hartree theory, including self-consistent states, Hartree-energy comparisons, and density-response calculations.

The package includes:

- Python drivers and supporting functions for the critical-coupling calculations.
- Saved density profiles and a routine for checking their Hartree energies.
- The `table_S4/` material, including tabulated results and the `symmetric_response/` routines for the accompanying response calculations.
- README files explaining the calculations, dependencies, commands, and output files.

This package uses Python, NumPy, and SciPy. Some self-consistency routines compile a small C++17 density kernel and require a suitable compiler. Follow the README accompanying `CDW_critical_coupling` and the README in `table_S4/symmetric_response/` for the relevant calculation.

## Getting started

1. Open [Functions-and-code](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Functions-and-code) to run a TB, Coulomb, or Hubbard calculation. Generate the matching lattice inputs, choose `p,q,g`, and follow that branch's README.
2. Open [Data](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Data) to inspect the selected numerical results already provided.
3. Open [Table-data-code](https://github.com/ana-djordjevic-98/Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices/tree/Table-data-code) to reproduce the CDW critical-coupling table calculations using the package documentation.

## Citation and reproducibility

If you use the code or data, please cite the associated research paper and the repository version used in your work. For a reproducible citation, identify the archived release and its version-specific DOI when available, and retain the relevant branch and commit identifiers together with the calculation settings and lattice inputs.
