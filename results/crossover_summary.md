# Crossover benchmark: when does sampling beat a direct QR?

Summary of the runs in `crossover_log.txt` (December 22, 2026), produced with `lsqr_crossover.m`.

Setup: MATLAB R2026a Update 4 on Windows, 12 computational threads, 64 GB RAM. Singular values are log-spaced with condition number 1e3, the LSQR tolerance is 1e-8 on the relative residual, and times are medians of 3 trials unless noted. One right-hand side per solve; setup time is included.

Test matrices:

- **dense**: `A = G*diag(sigma)*V'` with Gaussian `G` and orthogonal `V`.
- **sparse, column-scaled**: `A = S*diag(sigma)`, where `S` has 8 random nonzeros per row.
- **sparse, mixed**: `A = S*diag(sigma(perm))*V'` with `V` block-diagonal orthogonal (4-by-4 blocks), so column scaling alone cannot remove the ill-conditioning.

## Uniform sampling against a direct QR

Total time, with LSQR iterations in parentheses. The Uniform column uses the fastest tested `gamma = s/n`.

| Matrix | Uniform + LSQR | Q-less QR | QR with explicit Q |
|---|---|---|---|
| dense 8192 x 128 | 5.9 ms (gamma 8, 18 its) | 3.0 ms | 10.2 ms |
| dense 16384 x 1024 | 307 ms (gamma 4, 28 its) | 255 ms | 399 ms |
| dense 65536 x 2048 | 2.11 s (gamma 4, 28 its) | 2.38 s | 4.19 s |
| dense 131072 x 4096 (1 trial) | 9.10 s (gamma 4, 28 its) | 12.72 s | 24.03 s |
| sparse column-scaled 65536 x 1024 | 0.119 s (gamma 2, 71 its) | 0.947 s | not run |
| sparse column-scaled 262144 x 2048 | 0.773 s (gamma 2, 80 its) | 11.97 s | not run |

"Q-less QR" is `triu(qr([A b],0))` for dense matrices and `[C,R,p] = qr(A,b,0)` for sparse ones. "QR with explicit Q" is `[Q,R] = qr(A,0)` as in `lsqr_sampling.m`.

For dense matrices, sampling only passes the Q-less QR at about n = 2000. For sparse matrices it is 8 to 15 times faster at these sizes.

## All methods

Total time with iterations in parentheses, `gamma = 4` for every sampling rule.

| Method | dense 8192 x 128 | dense 65536 x 2048 | sparse column-scaled 65536 x 1024 | sparse mixed 65536 x 1024 |
|---|---|---|---|---|
| Q-less QR | 3.1 ms | 2.36 s | 0.92 s | 1.08 s |
| Normal equations + Cholesky | 1.2 ms | 0.86 s | 16 ms | 29 ms |
| Raw | 290 ms (1393) | not converged in 200 its (9.6 s) | 2.06 s (5365) | 8.50 s (5649) |
| Jacobi | 292 ms (1364) | not converged in 200 its (9.7 s) | 6.5 ms (9) | 7.33 s (4880) |
| Uniform | 7.8 ms (24) | 2.05 s (28) | 129 ms (34) | 192 ms (34) |
| RowNorm2 | 9.0 ms (26) | 2.21 s (27) | 200 ms (110) | 423 ms (128) |
| JacobiRows | 10.7 ms (26) | 2.36 s (27) | 131 ms (30) | 286 ms (63) |
| Mix | 9.5 ms (25) | 2.33 s (27) | 135 ms (32) | 212 ms (34) |
| Leverage | 19.3 ms (25) | 6.34 s (27) | 1.54 s (30) | 1.61 s (30) |

In the dense 65536 x 2048 column, Raw and Jacobi were capped at 200 iterations and stopped with a relative residual near 5e-3. The Normal equations and RowNorm2 entries of that column come from a separate run of the same matrix (block 3 of the log), in which the Q-less QR took 2.38 s.

On the larger sparse column-scaled matrix (262144 x 2048), Jacobi took 30 ms (8 its) against 12.1 s for the sparse QR and 0.82 s for Uniform; Raw did not converge in 2000 iterations.

## Notes

- **Accuracy differs.** LSQR stops at a relative residual of 1e-8, which leaves a relative solution error near 1e-6. The QR solves reach about 1e-13.
- **Normal equations are fastest at this condition number.** With kappa = 1e3 the Cholesky solve is faster than the QR and every sampling method in every column, with a relative error of 3e-10 or smaller. On the sparse mixed matrix with kappa = 1e7 its error rises to 5e-3, against 5e-7 for sampled LSQR (0.34 s) and 4e-10 for the sparse QR (1.10 s). In that run LSQR was asked for a residual of 1e-12 and stalled near 2e-11.
- **Jacobi only helps with column scaling.** When the ill-conditioning is a pure column scaling, Jacobi removes it in 8 or 9 iterations. For the dense and mixed matrices the column norms are already similar and Jacobi behaves like Raw.
- **RowNorm2 is not invariant to column scaling.** On the sparse matrices it needs 110 to 137 iterations where Uniform needs 34 or 35.
- **Leverage cannot win on time.** Its setup is a full QR, so it is slower than the direct solve by construction. For sparse matrices the scores are computed as row norms of `A/R` rather than from an explicit `Q`.
- **The dense matrices are not exactly those of `lsqr_sampling.m`.** Here `G` is not orthonormalized first, so the measured condition numbers range from 990 to 1053.
