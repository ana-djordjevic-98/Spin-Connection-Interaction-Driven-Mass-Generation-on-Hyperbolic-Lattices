# Spin-Connection-Interaction-Driven-Mass-Generation-on-Hyperbolic-Lattices

# Hyperbolic-lattice tight-binding, Coulomb, and Hubbard calculations

MATLAB codes for finite hyperbolic lattices `{p,q}`, covering the tight-binding (TB), Coulomb, and Hubbard models, each with and without a spin connection. The codes calculate the density of states (DOS) using the kernel polynomial method (KPM). The interacting calculations first determine self-consistent mean-field densities using exact diagonalization, then apply KPM to the resulting Hamiltonian.

This README documents the six entry scripts and shared functions in `Node03_rebuilt/`.

**The codes are not restricted to particular values of `p`, `q`, or `g`.** Set these parameters to the desired lattice and supply the corresponding `Neighbor(...).mat` and `PositionData(...).mat` files. The input lattice data can be generated using [Hyperbolic-lattice-TB-model-spin-connection](https://github.com/ana-djordjevic-98/Hyperbolic-lattice-TB-model-spin-connection); ensure that the generated files follow the filenames and variable formats described below. The interacting models require bipartite lattices, and the accessible system size depends on available memory.

Here `{p,q}` specifies the lattice geometry: `p` is the number of edges per polygon and `q` is the coordination number. **`g` counts the lattice generations used to build the finite sample.** For fixed `p,q`, changing `g` changes the number of included sites `N`; `g` is not itself the site count. Run several generations of the same `{p,q}` lattice to compare DOS, order parameters, and other obtained data as the system size increases.

## Requirements

- MATLAB and sufficient RAM for the selected lattice. The core serial calculations use base MATLAB; no Python installation is needed for these files.
- Parallel Computing Toolbox is optional, used only when `useParallel=true`. The supplied entry scripts use `false`.
- Lattice input MAT files for the chosen `p`, `q`, `g`, and, when required, `l`.
- A writable output directory. MATLAB results are saved in MAT v7.3 format.

No minimum MATLAB release or runtime benchmark has been established here. Some plotting routines use `fontsize`; if that function is unavailable in your release, use `plot=false` with the comparison function or adapt the font-setting calls.

## Main codes

Choose any desired `p,q,g` for which the matching lattice input files have been generated, then set the parameters in the corresponding entry script.

| Model | Without spin connection | With spin connection |
| --- | --- | --- |
| Noninteracting TB | `spinless_TB_KPM.m` | `spin_TB_KPM.m` |
| Coulomb / CDW mean field | `Coulomb_TB_KPM.m` | `Coulomb_SpinTB_KPM.m` |
| Hubbard / AFM mean field | `Hubbard_KPM.m` | `HubbardSpin_KPM.m` |

| Model | `node03_run` model name | Coupling |
| --- | --- | --- |
| TB without spin connection | `free` | None |
| TB with spin connection | `free_spin` | None |
| Coulomb without spin connection | `coulomb` | `V` |
| Coulomb with spin connection | `coulomb_spin` | `V` |
| Hubbard without spin connection | `hubbard` | `U` |
| Hubbard with spin connection | `hubbard_spin` | `U` |

Set the coupling point or scan range, KPM parameters, and paths for each calculation. To compare with and without spin connection, use the same lattice, hopping, DOS projection, and consistent numerical settings. To compare different system sizes, keep `p,q` fixed and vary `g` using a matching input pair for each generation.

### 1. TB model without spin connection

Run `spinless_TB_KPM.m`, or call `node03_run('free',settings)`.

The code constructs one `N`-by-`N` hopping block with hopping `-t` on each nearest-neighbor bond. No self-consistency loop is required. Outputs are the DOS and energy grid, with an optional saved hopping Hamiltonian `H0`.

### 2. TB model with spin connection

Run `spin_TB_KPM.m`, or call `node03_run('free_spin',settings)`.

The hopping contains coordinate-dependent phases. For an oriented bond `(i,j)`, the implementation uses

```text
z_ij     = l^2 - zu(i)*conj(zu(j))
phase_ij = sqrt(z_ij/conj(z_ij))
h_up     = -t*phase_ij
h_down   = -t/phase_ij
```

Reverse hoppings are the complex conjugates. The two spin blocks have no spin mixing and are assembled in the interleaved basis `(1 up, 1 down, 2 up, 2 down, ...)`, giving a `2N`-by-`2N` Hamiltonian. Rebuilding these hoppings requires the position coordinates `zu` with `abs(zu)<l`. The optional saved Hamiltonian is `H0s`.

### 3. Coulomb model without spin connection

Run `Coulomb_TB_KPM.m`, or call `node03_run('coulomb',settings)` with `settings.V`.

This is a nearest-neighbor Hartree/CDW calculation with one hopping block. It does not evaluate a general long-range `1/r` interaction. With `hartreeNeighbors='same_generation'`, only neighbor bonds whose endpoints have equal `g1` labels contribute to the Hartree potential. All nearest-neighbor bonds remain in the hopping Hamiltonian.

The self-consistency loop occupies levels strictly below `mu` (currently zero) and updates the CDW amplitude from `abs(n_i-0.5)`. The Hartree potential is `V*A_H*(a.*density)`, where `a=+1/-1` labels the two sublattices and `A_H` is the selected Hartree adjacency matrix. Outputs include `deltaCDW`, `deltaA`, and `deltaB`.

### 4. Coulomb model with spin connection

Run `Coulomb_SpinTB_KPM.m`, or call `node03_run('coulomb_spin',settings)` with `settings.V`.

This uses the two spin-connection hopping blocks and the same Hartree potential on both blocks. The CDW update uses the mean occupation of the two spin states at each spatial site, so its amplitude is reported per spin component. The entry script uses `hartreeNeighbors='same_generation'`.

For both Coulomb entry scripts, the current self-consistency settings are `tol=1e-3`, `maxIter=1000`, and `alpha=1`. Setting `hartreeNeighbors='all'` includes all nearest-neighbor Hartree bonds and changes the interaction prescription.

### 5. Hubbard model without spin connection

Run `Hubbard_KPM.m`, or call `node03_run('hubbard',settings)` with `settings.U`.

There are two identical spin-independent hopping blocks, with separate self-consistent on-site potentials:

```text
v_up(i)   = U*(n_down(i)-0.5)
v_down(i) = U*(n_up(i)-0.5)
```

The calculation occupies the lowest `N` levels across the combined `2N` spin states (half filling). Outputs include `deltaAFM`, `n_up`, and `n_dn`. **Without spin connection does not mean spinless for the Hubbard model**: both spin components are retained.

### 6. Hubbard model with spin connection

Run `HubbardSpin_KPM.m`, or call `node03_run('hubbard_spin',settings)` with `settings.U`.

The interaction and filling prescription match the preceding Hubbard calculation, while the two hopping blocks carry the spin-connection phases. Rebuilding the hopping therefore requires `zu`. Both Hubbard entry scripts currently use `tol=1e-5`, `maxIter=500`, and `alpha=0.4`.

## Required supporting functions

Keep the six entry scripts and these four shared functions together:

| File | Purpose |
| --- | --- |
| `node03_run.m` | Main driver: validates settings, loads lattice data, constructs or loads hopping blocks, runs self-consistency, invokes KPM, and saves results/checkpoints. |
| `node03_density.m` | Calculates exact zero-temperature occupations and local densities by dense Hermitian diagonalization of independent spin blocks, subject to `maxDenseGB`. |
| `node03_kpm.m` | Estimates the selected DOS using complex random-phase vectors, Chebyshev moments, Jackson damping, Gershgorin spectral bounds, and batched matrix-vector operations. |
| `node03_moments.m` | Computes Chebyshev moments for a block of vectors using doubling identities to reduce Hamiltonian applications. |

`node03_compare.m` is additionally required by the comparison scripts, but is not needed to run a simulation. Geometry loading, graph coloring, spin phases, Hartree potentials, checkpoint handling, and saving are local functions inside `node03_run.m`; no separate function files are needed for those steps.

The dependency chain is:

```text
entry script -> node03_run -> node03_kpm -> node03_moments
                          -> node03_density  [interacting models only]
comparison script -> node03_compare          [saved results only]
```

## Required lattice inputs

### Neighbor data

For every model, supply `Neighbor_p<P>_q<Q>_g<G>.mat`, with `<P>`, `<Q>`, and `<G>` replaced by your chosen `p`, `q`, and `g`.

| Variable | Format and meaning |
| --- | --- |
| `NN` | `N` rows and at least `q+1` columns. Column 1 is the site counter, not a hopping neighbor. Columns `2:q+1` hold one-based neighbor indices; zero denotes an absent neighbor. |
| `g1` | `N` finite generation labels, required when the Coulomb Hartree prescription is `same_generation`. |

Neighbor lists must be reciprocal and contain no self-neighbors. The interacting codes require a bipartite graph with both sublattices present; this is checked by graph coloring.

### Position data

The loader first looks for `PositionData(l<L>)_p<P>_q<Q>_g<G>.mat`, using `%.15g` formatting for `L`, then falls back to `PositionData_p<P>_q<Q>_g<G>.mat`. A matching input pair has the form:

```text
Neighbor_p<P>_q<Q>_g<G>.mat
PositionData(l<L>)_p<P>_q<Q>_g<G>.mat
```

Position files contain `zu`, a vector of `N` finite complex coordinates. These coordinates are required to rebuild spin-connection hopping and to select a `disk` or `legacy_strip` DOS projection. When `g1` is absent from the neighbor file, the loader accepts it from the position file as a compatibility fallback.

Position data must be beside the neighbor file that the loader actually selects. The loader does not read the separately named `SpinConnectionPositionData...mat` files.

The neighbor-file search order is `dataDir`, `dataDir/data`, the code folder, then its `data/` subfolder. Generate the lattice inputs using [Hyperbolic-lattice-TB-model-spin-connection](https://github.com/ana-djordjevic-98/Hyperbolic-lattice-TB-model-spin-connection), then make the corresponding MAT files available in one of these locations. These model entry scripts consume the lattice data rather than generating the geometry themselves.

## Running the calculations

### Run an entry script

1. Set MATLAB's Current Folder to `Node03_rebuilt`.
2. Generate the neighbor and position inputs for the desired `p,q,g`, and put the matching MAT files there or in its `data/` subfolder.
3. Open an entry script and set `p,q,g` to match those inputs, along with the coordinate scale, coupling range, numerical settings, and paths.
4. Run the script, for example:

```matlab
spin_TB_KPM
```

By default, entry scripts read from and write to `pwd`. Each interaction script runs a coupling scan, writing one result file per coupling. After a scan, the workspace variable `result` contains only the last coupling; all completed couplings remain in separate saved files.

When `hamiltonianSource='rebuild'`, no preliminary free-TB run is needed before an interaction calculation.

### Run one parameter point directly

First define `p`, `q`, `g`, `l`, and `t` in the MATLAB workspace for your chosen lattice, coordinate scale, and hopping. The following example uses those choices and reduced KPM settings for an initial calculation; it does not establish publication-level convergence.

```matlab
codeDir = pwd;  % Run this from Node03_rebuilt.
addpath(codeDir);
settings = struct('p',p,'q',q,'g',g,'l',l,'t',t, ...
    'dataDir',codeDir,'outputDir',fullfile(codeDir,'results_example'), ...
    'M',256,'R',16,'Npts',2001,'seed',1,'batchSize',4, ...
    'bulkMode','all','hamiltonianSource','rebuild', ...
    'useParallel',false,'threads',4, ...
    'maxDenseGB',4,'maxKpmGB',1,'plot',false);

result = node03_run('free',settings);
plot(result.Egrid,result.DOS);
xlabel('Energy'); ylabel('DOS per selected basis state');
```

To calculate another model with the same lattice and paths, replace the last call with one of:

```matlab
result = node03_run('free_spin',settings);

settings.V = 0.5;
settings.mu = 0;
settings.hartreeNeighbors = 'same_generation';
result = node03_run('coulomb',settings);
% Or: result = node03_run('coulomb_spin',settings);

settings.U = 2;
result = node03_run('hubbard',settings);
% Or: result = node03_run('hubbard_spin',settings);
```

For an interacting run, set `tol`, `maxIter`, and `alpha` explicitly when reproducing a particular calculation. Exact diagonalization may require substantially more memory and time than a free-TB KPM calculation on the same lattice.

### Windows command-line launcher

The optional launcher accepts one of the six entry-script names without `.m`:

```powershell
.\run_node03_windows.cmd spin_TB_KPM
```

It runs MATLAB without the desktop and writes a log to `logs/<script>.log`. With no argument it selects `HubbardSpin_KPM`. Edit `NODE03_MATLAB` in the launcher if MATLAB is not on the system path.

## Settings and numerical conventions

| Setting | Meaning |
| --- | --- |
| `p`, `q` | Lattice geometry `{p,q}`: polygon edge count and coordination number. Choose any supported geometry with matching input files. |
| `g` | Number of lattice generations used to build the sample; determines its site count together with `p,q` and the generation procedure. Vary `g` at fixed `p,q` to compare different system sizes. |
| `l` | Coordinate scale entering the spin-connection phase; must match the input coordinates. |
| `t`, `U`, `V`, `mu` | Hopping, Hubbard coupling, Coulomb/Hartree coupling, and Coulomb occupation threshold/chemical potential. Energies are in the units set by `t`. |
| `M`, `R`, `Npts` | Number of Chebyshev moments, random-phase samples, and DOS grid points. |
| `seed`, `initialSeed` | KPM random seed and self-consistent initialization seed, respectively. |
| `batchSize` | Random vectors processed together; may be reduced automatically to respect `maxKpmGB`. |
| `scaleMargin`, `xmax` | Spectral scaling margin and maximum absolute scaled grid coordinate; defaults are `0.05` and `0.98`. |
| `alpha`, `tol`, `maxIter` | Density mixing factor, maximum-component residual tolerance before mixing, and iteration limit. |
| `threads` | Requested MATLAB computational thread count; supplied entry scripts request 12. Adapt to the machine. |
| `maxDenseGB`, `maxKpmGB` | Estimated numerical memory budgets in decimal GB; entry scripts set 40 and 8. They do not measure available system RAM. |
| `useParallel`, `workers` | Opt-in parallel KPM and requested worker count. An existing pool is left unchanged and the calculation uses serial KPM in that case. |
| `checkpointEvery`, `resume` | Checkpoint interval and restart switch for interacting runs. |
| `plot`, `saveHamiltonian` | Optional DOS figure and saving of the free hopping Hamiltonian during free-model runs. |

### DOS projection and normalization

The solver accepts these `bulkMode` values:

- `all`: every spatial site, including boundary sites; this is the setting in all six supplied entry scripts.
- `indices`: the one-based spatial indices in `bulkIndices`.
- `disk`: sites with `abs(zu)<=bulkRadius`.
- `legacy_strip`: sites with `abs(real(zu))<=bulkRadius`.

These choices project the DOS; they do not remove sites from the Hamiltonian. AFM and CDW order parameters are averaged over the full sublattices regardless of `bulkMode`.

The DOS is normalized per selected basis state. With two spin blocks it is averaged over both spin components, rather than summed per spatial site. `kpmInfo.integralOnGrid` records its numerical grid integral; inspect it together with the energy range and KPM resolution. Direct subtraction of spectra with different broadening scales can include smoothing differences.

The reported order parameters are:

```text
deltaCDW = 0.5*(mean_A(density) + mean_B(density))

deltaAFM = 0.5*(mean_A(n_up-0.5) + mean_A(0.5-n_down)
             + mean_B(0.5-n_up) + mean_B(n_down-0.5))
```

`deltaA` and `deltaB` are length-`N` CDW amplitude arrays, zero outside their respective sublattices. They are not the raw site occupations.

## Saved outputs and checkpoints

| Model | Result filename pattern |
| --- | --- |
| TB without connection | `FreeTBDOS_p<P>_q<Q>_g<G>_l<L>.mat` |
| TB with connection | `FreeSpinTBDOS_p<P>_q<Q>_g<G>_l<L>.mat` |
| Coulomb without connection | `CoulumbTBDOS_p<P>_q<Q>_g<G>_l<L>_V<V>.mat` |
| Coulomb with connection | `CoulumbSpinTBDOS_p<P>_q<Q>_g<G>_l<L>_V<V>.mat` |
| Hubbard without connection | `HubbardTBDOS_p<P>_q<Q>_g<G>_l<L>_U<U>.mat` |
| Hubbard with connection | `HubbardSpinTBDOS_p<P>_q<Q>_g<G>_l<L>_U<U>.mat` |

The historical spelling **`Coulumb`** is intentional in output filenames. Fractional `l`, `U`, and `V` values use `%.15g` formatting.

Free-model runs additionally save `FreeTBHamiltonian_...mat` containing `H0`, or `FreeSpinTBHamiltonian_...mat` containing `H0s`, when `saveHamiltonian=true`. Interaction runs may read such files with `hamiltonianSource='saved'` or `'auto'`; their encoded hopping and phases are then used as stored. The supplied entry scripts explicitly rebuild instead.

Result MAT files store fields at the top level, not inside a variable named `result`:

```matlab
saved = load(result.outputFile);
plot(saved.Egrid,saved.DOS);
disp(saved.converged);
```

Common fields include `DOS`, `Egrid`, `config`, `converged`, `scfHistory`, `scfInfo`, `kpmInfo`, `bulkSites`, `spatialSites`, `inputInfo`, `outputFile`, and `elapsedSeconds`. Hubbard runs add `n_up` and `n_dn`; Coulomb runs add `deltaA` and `deltaB`. The unused order parameter is `NaN`.

For interacting runs, `scfHistory` columns are iteration number, residual, and iteration time in seconds. A result may still be saved after failing to converge: check `converged` before using it in analysis.

Checkpoints use the result stem plus `_checkpoint.mat` and contain a `checkpoint` structure. Set `resume=true` with matching model settings and inputs to resume. Incompatible checkpoints are rejected. Use separate output folders for different numerical settings: filenames do not encode every option, so rerunning the same lattice/coupling in the same folder replaces existing results.

## Comparison and analysis scripts

These scripts read previously saved calculations; they are not required for running the six models.

| Script | Purpose / dependency |
| --- | --- |
| `comparing_deltaAFM.m` | Compares Hubbard `deltaAFM(U)` with and without spin connection using `node03_compare('afm',options)`. |
| `comparing_deltaCDW.m` | Compares Coulomb `deltaCDW(V)` using `node03_compare('cdw',options)`. |
| `DeltaTB_DOS.m` | Calculates `DOS_with_connection-DOS_without_connection` through `node03_compare('delta',options)`. |
| `DeltaDOSTB_bulk_combined.m` | Combines DOS differences across generations; first produce the individual difference files. |
| `Plot_comparing.m` | Compares free-model DOS curves across generations. |
| `Critical_Coulomb.m`, `Critical_Hubbard.m` | Plots hard-coded gap and reduced-coupling arrays; does not recompute a critical coupling or fit an exponent. |

Edit lattice parameters, `resultDir`, and coupling `values` to match the completed calculations. Define `Vvalues` as the vector of Coulomb couplings calculated in both spin-connection variants; every requested point must have a corresponding saved result.

For example, after completing both Coulomb scans for your chosen `p,q,g`:

```matlab
options = struct('p',p,'q',q,'g',g,'l',l, ...
    'resultDir',settings.outputDir,'values',Vvalues, ...
    'plot',false,'save',true);
comparison = node03_compare('cdw',options);
```

The comparison helper rejects explicitly unconverged results and checks available lattice/projection metadata. It interpolates differing DOS grids only within their common energy range. Legacy files without metadata cannot be fully validated; gap estimates from thresholded KPM spectra also depend on resolution and the chosen threshold.

### Compare the same `{p,q}` lattice across different generations

**Keep `p,q` fixed and repeat the calculations for each desired generation count `g`.** Generate a matching neighbor/position input pair for every `g`. Increasing the number of generations changes the number of sites, allowing comparison of the obtained data across system sizes for the same lattice geometry. The actual site count of each saved run is recorded in `spatialSites`.

Keep the coordinate scale, hopping, interaction prescription, coupling grid, and DOS-selection rule consistent. Check KPM resolution and sampling accuracy across sizes so that numerical differences can be distinguished from size dependence.

For free-TB DOS, first run both `spinless_TB_KPM.m` and `spin_TB_KPM.m` for every desired `g`. Set `gValues` in MATLAB to the vector of completed generation counts, and use:

```matlab
options = struct('p',p,'q',q,'l',l, ...
    'generations',gValues,'resultDir',settings.outputDir, ...
    'plot',true,'save',true);
comparison = node03_compare('dos_generations',options);
```

This overlays the DOS curves for the same `p,q` across the selected generations, with and without spin connection. `Plot_comparing.m` provides an entry script for this comparison.

To compare the spin-connection-induced DOS difference across generations, first compute the difference for each generation, then combine the saved differences:

```matlab
options = struct('p',p,'q',q,'l',l, ...
    'generations',gValues,'resultDir',settings.outputDir, ...
    'plot',false,'save',true);
for generation = gValues(:).'
    options.g = generation;
    node03_compare('delta',options);
end
options.plot = true;
comparison = node03_compare('delta_generations',options);
```

For Hubbard and Coulomb results, calculate `deltaAFM(U)` or `deltaCDW(V)` for each `g` on the same coupling grid, then compare the resulting curves across generations. Gap estimates can likewise be compared at fixed `p,q` using a consistent extraction threshold and numerical resolution.
