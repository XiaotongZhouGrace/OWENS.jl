# SNL34m coupled power sweep

Run `bash code/run.sh` from this directory, then `python3 code/compare_power.py`. The runner skips complete 24,000-row histories. The 36.75 rpm history was reused from the matching Vertical Discretization V2 run. Each other target ran in a separate Julia process. For a fresh individual case run `julia --startup-file=no code/coupled_sweep.jl 37.5`.

The DMS/ROM simulations use 10 m/s inflow, 0.0125 s steps, 120 azimuth bins, 70 slices and 60 nominal blade elements. Generator control and drivetrain dynamics are enabled. Each record covers 300 s. Means are time integrals over the final 34 complete turns. The two 17-turn means differ by less than 0.009 kW at every target.

![Power comparison](results/power_comparison.png)

Both powers increase through 38 rpm. There is no interior maximum. Under a full-run 38 rpm ceiling the highest shaft power sampled is 216.270 kW at 37.5 rpm. With the ceiling applied only in the last 60 seconds it is 216.438 kW at 37.75 rpm. Neither establishes a continuous optimum. Recheck actual speed including transients for every intracycle profile.

Generator torque times generator speed exceeds the reported aerodynamic torque times rotor speed by 0.63–0.71 kW on average. Resolve the power balance before interpreting small gains or inferring electrical output. Equivalent ranges use m = 3 and 1 Hz for sensitivity only. Curvature is a local blade proxy, not fatigue damage.

The sibling directories retain the earlier broad aerodynamic screening and coarse-grid validation data for reproducibility. Use results/power_summary.csv for the new paired comparison.
