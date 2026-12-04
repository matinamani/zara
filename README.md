# GNU Octave engineering projects

The workspace contains independent projects with source files and documentation. Projects that export plots or data keep them in their own `outputs/` directory.

- [Static aeroelasticity](aeroelastic/README.md): cantilever twist, deflection, divergence, and parameter comparisons. Edit `aeroelastic/run_static.m`.
- [Plain channel buckling](channel-buckling/README.md): minimum two-term Ritz buckling coefficients versus gamma. Edit `channel-buckling/run_channel_minimum.m`.
- [Rectangular plate buckling](plate-buckling/README.md): critical stresses for one, two, and three transverse polynomial terms under a linear stress gradient. Edit `plate-buckling/run_plate_buckling.m`; this calculation creates no plots.

Run from this workspace directory:

```sh
octave-cli --quiet aeroelastic/run_static.m
octave-cli --quiet channel-buckling/run_channel_minimum.m
octave-cli --quiet plate-buckling/run_plate_buckling.m
```

The runners locate their project files automatically and also work when launched from inside their project directory. The plotting runners locate `shared/apply_light_plot_style.m` and wait for Enter before exiting. In an environment without a graphics toolkit, the channel runner still calculates and saves CSV results. The plate runner prints the buckling coefficients and supports optional dimensional stresses.

Run the aeroelastic numerical checks from the workspace root:

```sh
octave-cli --quiet --eval "addpath('aeroelastic'); test_static_aeroelastic"
```

The Persian explanation of the aeroelastic code is in `aeroelastic/README.md`. Historical Octave playground notes are preserved in [shared/octave-notes.md](shared/octave-notes.md).
