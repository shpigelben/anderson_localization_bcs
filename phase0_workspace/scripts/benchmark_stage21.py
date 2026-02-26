from __future__ import annotations

import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / ".mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(ROOT / ".cache"))

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

matplotlib.use("Agg")

SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from bcs.model import SiteSystem
from bcs.scalable import ground_state_energy_sparse, sector_dimension


def timed(fn):
    t0 = time.perf_counter()
    out = fn()
    dt = time.perf_counter() - t0
    return out, dt


def main() -> None:
    out_fig = ROOT / "docs" / "figures" / "scaling_runtime_comparison.png"
    out_fig.parent.mkdir(parents=True, exist_ok=True)

    J, V, U = 1.0, 0.4, 1.0
    sizes = [8, 10, 12, 14]
    dense_max = 10  # keep runtime manageable

    rows = []
    dense_times = []
    sparse_times = []
    dense_sizes = []
    sparse_sizes = []
    sparse_dims = []

    for n in sizes:
        system = SiteSystem(n)

        dense_e0 = None
        dense_t = None
        if n <= dense_max:
            dense_e0, dense_t = timed(
                lambda: float(np.min(np.linalg.eigvalsh(system.hamiltonian(J=J, V=V, U=U))))
            )
            dense_sizes.append(n)
            dense_times.append(dense_t)

        e_even, t_even = timed(
            lambda: ground_state_energy_sparse(system, J=J, V=V, U=U, parity="even")
        )
        e_odd, t_odd = timed(
            lambda: ground_state_energy_sparse(system, J=J, V=V, U=U, parity="odd")
        )
        sparse_e0 = min(e_even, e_odd)
        sparse_t = t_even + t_odd

        sparse_sizes.append(n)
        sparse_times.append(sparse_t)
        sparse_dims.append(sector_dimension(system, parity="even"))

        err = None if dense_e0 is None else abs(dense_e0 - sparse_e0)
        rows.append(
            {
                "N": n,
                "dim_full": system.dim,
                "dim_parity": sector_dimension(system, parity="even"),
                "dense_time_s": dense_t,
                "sparse_time_s": sparse_t,
                "dense_e0": dense_e0,
                "sparse_e0": sparse_e0,
                "abs_error": err,
            }
        )

    # Plot timings
    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(sparse_sizes, sparse_times, marker="o", label="Sparse parity sectors (eigsh)")
    if dense_sizes:
        ax.plot(dense_sizes, dense_times, marker="s", label="Dense full eigvalsh")
    ax.set_xlabel("Number of sites N")
    ax.set_ylabel("Wall time (s)")
    ax.set_title("Stage 2.1 runtime comparison")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_fig, dpi=140)
    plt.close(fig)

    lines = [
        "# Stage 2.1 Scaling Benchmark",
        "",
        "Ground-state energy benchmark for canonical model parameters:",
        f"- `J={J}`, `V={V}`, `U={U}`",
        f"- Dense method run for `N <= {dense_max}`",
        "",
        "## Results table",
        "",
        "| N | full dim | parity dim | dense time (s) | sparse time (s) | |E0_dense - E0_sparse| |",
        "|---:|---:|---:|---:|---:|---:|",
    ]

    for r in rows:
        dense_t = "-" if r["dense_time_s"] is None else f'{r["dense_time_s"]:.4f}'
        err = "-" if r["abs_error"] is None else f'{r["abs_error"]:.3e}'
        lines.append(
            f'| {r["N"]} | {r["dim_full"]} | {r["dim_parity"]} | {dense_t} | {r["sparse_time_s"]:.4f} | {err} |'
        )

    lines += [
        "",
        "## Figure",
        "![Runtime comparison](figures/scaling_runtime_comparison.png)",
        "",
        "## Recommendation",
        "Promote parity-sector sparse (`eigsh`) as the default for interacting runs when only low-energy states are required.",
        "Keep dense full diagonalization as a reference method for small `N` validation.",
    ]

    (ROOT / "docs" / "scaling_benchmark.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
