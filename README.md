# GNU Octave engineering projects

The workspace contains two projects, each with its source files, documentation, and an `outputs/` directory for plots and data.

- [Static aeroelasticity](aeroelastic/README.md): cantilever twist, deflection, divergence, and parameter comparisons. Edit `aeroelastic/run_static.m`.
- [Plain channel buckling](channel-buckling/README.md): minimum two-term Ritz buckling coefficients versus gamma. Edit `channel-buckling/run_channel_minimum.m`.

Run from this workspace directory:

```sh
octave-cli --quiet aeroelastic/run_static.m
octave-cli --quiet channel-buckling/run_channel_minimum.m
```

The runners locate their project files and `shared/apply_light_plot_style.m` automatically. They also work when launched from inside their project directory. Plot windows wait for Enter before exiting. In an environment without a graphics toolkit, the channel runner still calculates and saves CSV results.

Run the aeroelastic numerical checks from the workspace root:

```sh
octave-cli --quiet --eval "addpath('aeroelastic'); test_static_aeroelastic"
```

The Persian explanation of the aeroelastic code is in `aeroelastic/README.md`. Historical Octave playground notes are preserved in [shared/octave-notes.md](shared/octave-notes.md).
