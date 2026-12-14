# SNL34m vertical and structural resolution

Five 300 s runs used DMS, ROM (200 modes), generator control, a flexible drivetrain, 10 m/s inflow, a 36.75 rpm target, 120 azimuth bins and a 0.0125 s time step. The blade support stations add two elements to each nominal blade grid. Each full run has 24,000 time samples and 4,800 diagnostic frames from the last 60 s.

![Blade 1 load and curvature comparison](diagnostics.png)

## Comparison at 92.5% of blade height

| Slices | Actual elements | Mechanical power (kW) | Mean curvature (10⁻⁶/m) | Cyclic standard deviation (10⁻⁶/m) |
|---:|---:|---:|---:|---:|
| 35 | 62 | 215.441 | −2481.7 | 530.0 |
| 70 | 62 | 215.431 | −2467.9 | 582.4 |
| 140 | 62 | 215.283 | −2464.1 | 614.1 |
| 70 | 122 | 215.594 | −3510.2 | 624.2 |
| 140 | 122 | 215.553 | −3506.4 | 655.8 |

Changes below use the coarser result as denominator. Increasing 70 to 140 slices raised cyclic curvature by 5.45% and 5.06% on the two structural grids. At mid-height it fell by 0.85% and 0.32%. The response depends on location.

At 140 slices, refining the structural grid increased the magnitude of mean curvature by 42.3%, cyclic standard deviation by 6.78% and mean mechanical power by 0.13%. The mean offset warrants a separate check of structural equilibrium, section properties, support constraints, retained modes and curvature recovery under common loads. These runs do not quantify fatigue damage or locate the power optimum.

## Method and limitations

Use revolutions 150–183, from cumulative turn 149 to 183. Mechanical power uses time integration. Curvature uses the first stored κ_y sample per element assigned to its midpoint, interpolated in normalized vertical height, then averaged at 1° phase increments across 34 turns. The standard deviation describes that phase-averaged waveform. The original baseline column uses an end-relative element index, which changes physical position under refinement. Use stations.csv for cross-grid comparisons.

The top panels compare the three aerodynamic grids on the same 62-element blade. The lower panels include both structural grids. Solid and dashed curves use nominal nbelem of 60 and 120 respectively.

The raw force and moment are midpoint estimates from local normal and tangential loads on the piecewise-linear blade. The nodal result uses assembled forces and couples. Moments are about the lower blade attachment in blade 1 mesh coordinates. The 1P amplitudes of Fx and My agree between estimates to within 0.06% in all five cases. Global agreement cannot rule out local redistribution, quadrature effects or structural amplification.

## Files

- summary.csv contains the power, load and curvature comparison.
- stations.csv contains eight fixed heights. cycles.csv contains phase averages and profiles.csv contains five selected angles.
- Each full run stores mesh.csv (node, normalized height, x, y, z, following element), slices.csv and baseline.csv. Float64 binary frames contain callback time, angle, normal then tangential loads in raw.bin, six components per node in nodes.bin and one curvature value per element in curvature.bin.
- Run python3 code/compare_diagnostics.py from Vertical Discretization to regenerate the figure and tables. The 2 s smoke test is excluded.
