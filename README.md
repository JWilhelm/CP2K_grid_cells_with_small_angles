# Grid collocation and integration of Gaussians in cells with small angles

Benchmark for the CP2K pull request that removes Inf/NaN from the CPU and REF grid kernels (`src/grid`) for Gaussians in non-orthorhombic cells with angles far from 90°.

## Test set

One s-type Gaussian (exponent 1.9523 bohr⁻², radius 7.302 bohr: the Se core Gaussian of a Bi₂Se₃ RPA force run, where the problem was found) in a rhombohedral cell with all three cell vectors 18 bohr long and all three angles α, 24×24×24 grid points. α = 20°, 22.5°, …, 90° (29 angles), each as a collocate task (grid values) and an integrate task (matrix element hab, forces and virial with a smooth periodic potential). 58 tasks in total, all written by `scripts/direct_sum.py scan <dir>`, which also computes the reference values by direct summation of exp(-ζ r²) over every grid point and every periodic image inside the radius (no tables, no recursions).

`general_acute_cell.task`: the new unit-test task of the PR (Bi₂Se₃ cell, 24.7°).

`regtest/Ar-rhombohedral-20deg.inp`: the new regtest of the PR, a PBE energy calculation of one Ar atom in a rhombohedral cell (10 Å, 20°) with `EPS_DEFAULT 1.0E-24`.

## What the PR changes

The CPU and REF kernels build exp(-ζ r²) in a non-orthorhombic cell as a product of three 2D tables. With r = a + b + c along the three cell vectors, a table holds e.g. exp(-ζ (½a² + 2a·b + ½b²)); for cell angles below 60° or above 120° this exponent can be positive, and for a large radius a table entry overflows. The PR fills the tables for the wider Gaussian exp(-ζ r² / 2ⁿ) and squares the product of the three entries n times. n is the smallest number that keeps all table entries within [1e-100, 1e100]; it is computed from the cell and the radius before the tables are filled. For n = 0 the code does the same as the current CP2K master.

## Runs

`grid_miniapp.x` and `grid_unittest.x` built standalone from `src/grid` (`make CC=gcc LIBS="-lm -lopenblas"`) of the current CP2K master (a92aaede86) and of the PR branch, Otus (PC2), GCC 14.3, `OMP_NUM_THREADS=4`.

- `outputs/scancpu_<master|pr>.txt`: `grid_miniapp.x --backend cpu [--integrate] 1 <task>`
- `outputs/scanref_<master|pr>.txt`: `grid_miniapp.x --backend ref --batch 1 [--integrate] 1 <task>` (without `--batch` the miniapp calls the CPU kernel for every backend)
- `outputs/unittest_<master|pr>.txt`: `grid_unittest.x`
- `outputs/scan_direct_sum.txt`: direct-sum values of hab and the force for every angle
- `outputs/timing.txt`: seconds per collocate/integrate cycle, current master and PR, one thread, best of five
- `regtest/Ar-rhombohedral-20deg_<master|pr>.out`: CP2K outputs of the regtest input (2 MPI ranks × 2 threads)

## Result

`table_all_angles.md` (made by `scripts/make_table.py`): maximum relative deviation from the direct sum for every task.

| | NaN/Inf | overflow flag raised | largest finite deviation |
|---|---|---|---|
| current master, CPU | 6 of 58 (20°, 22.5°, 25°) | 10 of 58 (up to 30°) | 4.2e-15 |
| current master, REF | 2 of 58 (20°) | 7 of 58 (up to 30°) | 4.0e-15 |
| PR, CPU | 0 of 58 | 0 of 58 | 1.4e-14 |
| PR, REF | 0 of 58 | 0 of 58 | 4.0e-14 |

Regtest input: the current master stops with "Hartree energy is an abnormal value (NaN/Inf)"; with the PR the SCF converges in 5 steps (total energy -21.000155665269 Ha, CP2K run time 1.0 s).

Unit test: of the 32 runs of the existing tasks with the CPU kernel, 28 give exactly the numbers of the current master (n = 0); the four others (`general_skewed.task`, `general_tau.task`: strongly skewed cell or large radius, n > 0) differ by less than 3e-15 relative.

Timing (`outputs/timing.txt`, all non-orthorhombic sample tasks of `src/grid/sample_tasks`, best of 5 runs): CPU and REF kernel are within 6 % of the current master or faster.
