"""Compare SuperLU orderings on identical MomentRT systems with isolated peak RSS.

Run from the checkout with python -m tools.benchmark_orderings. Use
--orderings COLAMD MMD_AT_PLUS_A for a quick comparison on larger meshes.
METIS requires pymetis >= 2025.2.2 and SCOTCH requires gord from SCOTCH 7.

Each worker uses CSC input, discards one warmup, and checks every solution
against COLAMD. Built-in ordering time is part of SuperLU factorization.
Total time includes external ordering and permutation, excludes assembly
and diagnostics. Peak RSS includes Python and factor extraction, excludes
the separate gord process. Fill counts the shared diagonal only once.
"""

from __future__ import annotations
import argparse
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from unittest.mock import patch
import numpy as np
from scipy import sparse
from scipy.sparse import linalg

try:
    import resource
except ImportError:
    resource = None

BUILTIN = ("COLAMD", "MMD_AT_PLUS_A", "MMD_ATA", "NATURAL")
ORDERINGS = (*BUILTIN, "RCM", "METIS", "SCOTCH")


def permutation(*, matrix: sparse.csc_matrix, ordering: str) -> np.ndarray:
    """Return original indices in elimination order for a square sparse operator."""
    pattern = matrix.astype(bool)
    graph = (pattern + pattern.T).tocsr()
    graph.setdiag(False)
    graph.eliminate_zeros()
    graph.sort_indices()
    size = graph.shape[0]

    if ordering == "RCM":
        indices = sparse.csgraph.reverse_cuthill_mckee(graph, symmetric_mode=True)
    elif ordering == "METIS":
        import pymetis

        adjacency = pymetis.CSRAdjacency(graph.indptr, graph.indices)
        indices, _ = pymetis.nested_dissection(
            adjacency=adjacency, options=pymetis.Options(seed=42)
        )
    elif ordering == "SCOTCH":
        rows = np.split(graph.indices, graph.indptr[1:-1])
        lines = [f"0\n{size} {graph.nnz}\n0 000"]
        lines.extend(f"{len(row)} " + " ".join(map(str, row)) for row in rows)
        result = subprocess.run(
            ["gord", "-Cd"],
            input="\n".join(lines) + "\n",
            text=True,
            capture_output=True,
            check=True,
        )
        # SCOTCH returns (vertex, rank) pairs in arbitrary order.
        pairs = np.loadtxt(result.stdout.splitlines()[1:], dtype=int, ndmin=2)
        if not np.array_equal(np.sort(pairs[:, 1]), np.arange(size)):
            raise ValueError("Invalid SCOTCH ranks.")
        indices = pairs[np.argsort(pairs[:, 1]), 0]
    else:
        raise ValueError(f"Unknown external ordering {ordering}")

    if not np.array_equal(np.sort(indices), np.arange(size)):
        raise ValueError(f"Invalid permutation from {ordering}")
    return np.asarray(indices)


def measure(*, directory: Path, ordering: str, repeats: int) -> dict[str, object]:
    """Time one warmup and repeated fresh factorizations of a saved FEM system."""
    matrix = sparse.load_npz(directory / "matrix.npz")
    load = np.load(directory / "load.npy")
    reference = np.load(directory / "reference.npy")
    samples = []
    errors = []
    residuals = []
    for trial in range(repeats + 1):
        start = time.perf_counter()
        if ordering in BUILTIN:
            operator, rhs, method = matrix, load, ordering
        else:
            indices = permutation(matrix=matrix, ordering=ordering)
            operator = matrix[indices, :][:, indices].tocsc()
            rhs, method = load[indices], "NATURAL"

        prepared = time.perf_counter()
        factors = linalg.splu(operator, permc_spec=method)
        factored = time.perf_counter()
        solution = factors.solve(rhs)
        if ordering not in BUILTIN:
            solution[indices] = solution.copy()
        finished = time.perf_counter()

        residuals.append(
            float(np.linalg.norm(matrix @ solution - load) / np.linalg.norm(load))
        )
        errors.append(
            float(np.linalg.norm(solution - reference) / np.linalg.norm(reference))
        )
        if not (residuals[-1] < 1e-8 and errors[-1] < 1e-8):
            raise ArithmeticError(f"{ordering} failed residual or solution check.")
        if trial:
            samples.append(
                [
                    prepared - start,
                    factored - prepared,
                    finished - factored,
                    finished - start,
                ]
            )
        lower, upper = factors.L.nnz, factors.U.nnz
        del factors, operator

    peak = None
    if resource is not None:
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if sys.platform != "darwin":
            peak *= 1024
    return dict(
        ordering=ordering,
        lower_nnz=lower,
        upper_nnz=upper,
        fill_ratio=(lower + upper - matrix.shape[0]) / matrix.nnz,
        peak_process_rss_bytes=peak,
        max_relative_residual=max(residuals),
        max_relative_solution_difference=max(errors),
        median_seconds=dict(
            zip(
                ("external_ordering", "factorization", "solve", "total"),
                np.median(samples, axis=0).tolist(),
            )
        ),
        total_seconds=[sample[-1] for sample in samples],
    )


def benchmark(
    *, solver: str, resolution_mm: float, orderings: list[str], repeats: int
) -> dict[str, object]:
    """Assemble one tetrahedral case and share its CSC operator with all workers."""
    from tools.benchmark_scaling import benchmark_case

    with tempfile.TemporaryDirectory() as temporary:
        directory = Path(temporary)
        # Capture the actual steady-state system without changing the solver API.
        with patch.object(linalg, "spsolve", wraps=linalg.spsolve) as solve:
            case = benchmark_case(solver_name=solver, resolution_mm=resolution_mm)
        solve.assert_called_once()
        matrix, load = solve.call_args.args
        matrix = matrix.tocsc()
        sparse.save_npz(directory / "matrix.npz", matrix)
        np.save(directory / "load.npy", load)
        np.save(
            directory / "reference.npy",
            linalg.splu(matrix, permc_spec="COLAMD").solve(load),
        )
        results = []
        for ordering in orderings:
            completed = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "tools.benchmark_orderings",
                    "--worker",
                    temporary,
                    "--orderings",
                    ordering,
                    "--repeats",
                    str(repeats),
                ],
                check=True,
                stdout=subprocess.PIPE,
                text=True,
            )
            results.append(json.loads(completed.stdout))
        return {
            **{
                key: case[key]
                for key in (
                    "solver",
                    "target_resolution_mm",
                    "nodes",
                    "tetrahedra",
                    "platform",
                    "python",
                    "numpy",
                    "scipy",
                )
            },
            "unknowns": matrix.shape[0],
            "matrix_nnz": matrix.nnz,
            "results": results,
        }


def main() -> None:
    """Print JSON measurements for each requested solver and mesh resolution."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--solvers", nargs="+", choices=("p1", "sp3", "p3"), default=("p1", "sp3", "p3")
    )
    parser.add_argument("--resolutions-mm", nargs="+", type=float, default=(1.0, 0.65))
    parser.add_argument("--orderings", nargs="+", choices=ORDERINGS, default=ORDERINGS)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.repeats < 1 or any(
        not np.isfinite(value) or value <= 0 for value in args.resolutions_mm
    ):
        parser.error("Use positive repetitions and finite positive resolutions.")
    if args.worker:
        print(
            json.dumps(
                measure(
                    directory=args.worker,
                    ordering=args.orderings[0],
                    repeats=args.repeats,
                )
            )
        )
        return

    skipped = {}
    if "METIS" in args.orderings and importlib.util.find_spec("pymetis") is None:
        skipped["METIS"] = "Install pymetis >= 2025.2.2."
    if "SCOTCH" in args.orderings and shutil.which("gord") is None:
        skipped["SCOTCH"] = "Provide SCOTCH 7 gord on PATH."
    available = [name for name in args.orderings if name not in skipped]
    if not available:
        parser.error(str(skipped))
    cases = [
        benchmark(
            solver=solver,
            resolution_mm=resolution,
            orderings=available,
            repeats=args.repeats,
        )
        for solver in args.solvers
        for resolution in args.resolutions_mm
    ]
    print(json.dumps({"skipped": skipped, "cases": cases}, indent=2))


if __name__ == "__main__":
    main()
