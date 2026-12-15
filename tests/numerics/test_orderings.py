"""Regression checks for sparse ordering measurements."""

from __future__ import annotations
from pathlib import Path
import numpy as np
import pytest
from scipy import sparse
from tools.benchmark_orderings import BUILTIN, measure


@pytest.mark.parametrize("ordering", (*BUILTIN, "RCM"))
def test_ordering_preserves_solution(tmp_path: Path, ordering: str) -> None:
    """Check original indexing against an asymmetric system with a known solution."""
    matrix = sparse.csc_matrix(
        [[6.0, 1, 0, 2], [1, 4, 0, 0], [0, 0, 5, 1], [1, 0, 2, 7]]
    )
    reference = np.array([3.0, -2.0, 7.0, 1.0])
    sparse.save_npz(tmp_path / "matrix.npz", matrix)
    np.save(tmp_path / "load.npy", matrix @ reference)
    np.save(tmp_path / "reference.npy", reference)

    report = measure(directory=tmp_path, ordering=ordering, repeats=2)

    assert report["max_relative_residual"] < 1e-12
    assert report["max_relative_solution_difference"] < 1e-12
    assert report["lower_nnz"] >= matrix.shape[0]
    assert report["upper_nnz"] >= matrix.shape[0]
    assert len(report["total_seconds"]) == 2
