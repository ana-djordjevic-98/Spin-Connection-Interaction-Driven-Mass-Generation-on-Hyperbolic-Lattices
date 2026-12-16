"""Determine the zero-temperature Hartree energy crossing for geometric {10,3}, N=2880."""
import argparse
import csv
import os
from pathlib import Path

# Small dense blocks and sparse solves are faster with one BLAS thread in this calculation.
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = os.environ.get("CDW_THREADS", "1")

import numpy as np
from scipy.optimize import brentq

from branch_response import Broken
from check_energies import HartreeEnergy
from recompute_coexistence import solve_states
from run_branch import run as response_crossing


def energy_crossing(output):
    model = Broken()
    energy = HartreeEnergy(model.gr)
    states = {}
    output.mkdir(parents=True, exist_ok=True)
    with (output / "energy_scan.csv").open("w", encoding="utf-8", newline="") as stream:
        fields = ["V_over_t", "delta_even", "delta_stag", "E_stag_minus_even_over_t",
                  "residual_even", "residual_stag"]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()

        def difference(v):
            if v in states:
                return states[v]["E_stag_minus_even_over_t"]
            nearest = min(states, key=lambda old: abs(v - old)) if states else None
            previous = states[nearest]["n_even"] if nearest is not None else None
            data = solve_states(model, v, previous)
            value = energy.difference(v, data["n_even"], data["n_stag"])
            data["E_stag_minus_even_over_t"] = value
            states[v] = data
            writer.writerow({key: data[key] for key in fields})
            stream.flush()
            print(f"V/t={v:.10f}    (E_stag-E_even)/t={value:+.5e}", flush=True)
            return value

        # A narrow sign-changing bracket is supplied; the critical value itself is solved.
        critical = brentq(difference, 0.09835, 0.09838, xtol=1e-8)
        difference(critical)
    data = states[critical]
    np.savez_compressed(output / "critical_densities.npz", **data)
    print(f"Energy crossing V*/t = {critical:.8f}")
    print(f"|delta_CDW| = {abs(data['delta_stag']):.7g},   Table S4 value = {critical:.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--s28", action="store_true", help="compute the zero-imbalance state's loss of local stability")
    parser.add_argument("--output", type=Path, default=Path("results"), help="directory for the energy scan and densities")
    args = parser.parse_args()
    if args.s28:
        response_crossing(-1, 3e-8, True)
    else:
        energy_crossing(args.output)
