# When does row sampling accelerate LSQR?

Code and report for the final project of MATH-GA 2043 Scientific Computing (NYU Courant, Fall 2026) by Eric Zhao.

The project compares LSQR with row-sampled preconditioners against plain LSQR, Jacobi scaling and a direct QR solve on least-squares problems that share the same condition number but have different singular value distributions.

## Files

| File | Purpose |
|---|---|
| `lsqr_sampling.m` | Main experiment. Builds the Gaussian, spread and clustered test matrices (8192 x 128, condition number 1e3), runs every method for three trials and writes `lsqr_comparison.csv`, `lsqr_summary.csv` and `lsqr_trials.csv`. |
| `lsqr_spectrum_demo.m` | Small demonstration that two matrices with the same condition number can need very different numbers of LSQR iterations. |
| `lsqr_crossover.m` | Benchmark function for one test matrix of a chosen size: dense or sparse, with the same methods as the main experiment plus a Q-less QR and a normal-equations Cholesky solve. Used to find when sampling beats a direct QR. |

Results of the crossover benchmark are in `results/`: `crossover_summary.md` has the tables and `crossover_log.txt` the raw MATLAB output.

## Methods compared

- `Raw`: LSQR with no preconditioner.
- `Jacobi`: LSQR with column-norm scaling.
- `Uniform`, `RowNorm2`, `JacobiRows`, `Mix`, `Leverage`: LSQR preconditioned by the triangular factor of `s = 4n` sampled and rescaled rows, with the sampling probabilities given by each rule.
- `DirectQR`: thin QR of the full matrix.

## Running

Requires MATLAB (tested on R2026a); no toolboxes are needed.

```matlab
lsqr_sampling          % main experiment, writes the three CSV files
lsqr_spectrum_demo     % condition number vs. spectrum demonstration
```

`lsqr_crossover` takes its test matrix as arguments; the calls used for the reported runs are listed in the header of the file. For example, the sparse 65536 x 1024 case with 8 nonzeros per row:

```matlab
sp = {'QlessQR','NormalChol','Raw','Jacobi','Uniform','Uniform','RowNorm2','JacobiRows','Mix','Leverage'};
lsqr_crossover(65536,1024,sp,[NaN NaN NaN NaN 2 4 4 4 4 4],3,1e-8,8,1e3,0,Inf)
```

Timings depend on the machine and the number of threads. The largest dense case (131072 x 4096) builds a 4.3 GB matrix and needs several times that in memory.
