# Original Octave exploration notes

These notes are retained from the initial playground. References to `main.m` and `examples/` are historical; those files are no longer present. See the [workspace README](../README.md) for the current projects.

Start the complete tour from this directory:

```sh
octave-cli --quiet main.m
```

For interactive exploration, start `octave-cli`, then enter:

```octave
main
addpath('examples')
matrices_demo
numerics_demo
data_demo
plots_demo
```

The examples are functions with local variables, so they can be rerun independently. Edit their inputs and rerun to see what changes.

## Suggested experiments

1. **Matrices:** change `A` and `b` in `examples/matrices_demo.m`. Compare `*` with `.*`, try `A'` for transpose, and inspect `A(:, 1)` for its first column. Indexing starts at 1.
2. **Numerical methods:** change the root function, integration bounds, or decay rate in `examples/numerics_demo.m`. Function handles such as `@(x) x.^2` can be passed to solvers.
3. **Data:** change the observations or polynomial degree in `examples/data_demo.m`. It demonstrates statistics, structs, cells, CSV, and MATLAB-compatible MAT files. Temporary files are removed afterward.
4. **Signals and plots:** change the frequencies or amplitudes in `examples/plots_demo.m`. The FFT needs no extra package. Plotting runs when a graphics toolkit is available.
5. **Write a function:** add an `.m` file under `examples/`, using the same name for the function and file, then call it from the prompt.

## Plotting on this machine

The initial environment has Octave 11.3.0 but no available graphics toolkit and no installed add-on packages. The tour reports this and skips the figure while still computing the FFT.

Inspect your environment with:

```octave
version
available_graphics_toolkits()
pkg list
```

To enable figures, install a graphics backend supported by your Octave build (such as gnuplot), or use an Octave build with Qt graphics. Restart Octave and check `available_graphics_toolkits()` again. Run `main` from an interactive session to keep figures available for exploration.

## Useful commands

```octave
help eig               % Help for a specific function
help ode45
lookfor integration    % Find functions by topic
whos                   % Inspect workspace variables
pwd                    % Current directory
which matrices_demo    % Locate a function
doc                    % Full manual, if installed
```

Octave supports much MATLAB syntax. These examples also intentionally show Octave-specific syntax, including `endif`, `endfunction`, `*=`, and `unwind_protect`; adapt these when moving code to MATLAB.
