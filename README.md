# Grid collocation and integration of Gaussians in cells with small angles

Benchmark for the CP2K pull request that removes Inf/NaN from the CPU and REF grid kernels (`src/grid`) for Gaussians in non-orthorhombic cells with angles far from 90°.

## Test set

One s-type Gaussian (exponent 1.9523 bohr⁻², radius 7.302 bohr: the Se core Gaussian of a Bi₂Se₃ RPA force run, where the problem was found) in a rhombohedral cell with all three cell vectors 18 bohr long and all three angles α, 24×24×24 grid points. α = 20°, 22.5°, …, 90° (29 angles), each as a collocate task (grid values) and an integrate task (matrix element hab, forces and virial with a smooth periodic potential). 58 tasks in total, all written by `scripts/direct_sum.py scan <dir>`, which also computes the reference values by direct summation of exp(-ζ r²) over every grid point and every periodic image inside the radius (no tables, no recursions).

`general_acute_cell.task`: the new unit-test task of the PR (Bi₂Se₃ cell, 24.7°).

## Runs

`grid_miniapp.x` and `grid_unittest.x` built standalone from `src/grid` (`make CC=gcc LIBS="-lm -lopenblas"`) of the current CP2K master and of the PR branch, Otus (PC2), GCC 14.3, `OMP_NUM_THREADS=4`.

- `outputs/scancpu_<master|pr>.txt`: `grid_miniapp.x --backend cpu [--integrate] 1 <task>`
- `outputs/scanref_<master|pr>.txt`: `grid_miniapp.x --backend ref --batch 1 [--integrate] 1 <task>` (without `--batch` the miniapp calls the CPU kernel for every backend)
- `outputs/unittest_<master|pr>.txt`: `grid_unittest.x`
- `outputs/scan_direct_sum.txt`: direct-sum values of hab and the force for every angle

## Result

`table_all_angles.md` (made by `scripts/make_table.py`): maximum relative deviation from the direct sum for every task.

| | NaN/Inf | overflow flag raised | largest finite deviation |
|---|---|---|---|
| current master, CPU | 6 of 58 (20°, 22.5°, 25°) | 10 of 58 (up to 30°) | 4.2e-15 |
| current master, REF | 2 of 58 (20°) | 7 of 58 (up to 30°) | 4.0e-15 |
| PR, CPU | 0 of 58 | 0 of 58 | 4.9e-15 |
| PR, REF | 0 of 58 | 0 of 58 | 5.2e-15 |

For 60°–90° the PR gives results bitwise identical to the current master (the old code path is kept there).
