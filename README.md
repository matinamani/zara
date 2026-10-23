# GNU Octave playground

## Static aeroelastic equations

Edit the illustrative inputs in `run_static.m`, then run:

```sh
octave-cli --quiet run_static.m
```

The script prints baseline tip twist, tip deflection, integrated lift, torque, and divergence pressure/speed. When graphics are available it draws four comparison panels (twist and deflection for offsets, and twist and deflection for speeds), then waits for Enter. There is no lift plot.

Edit `e_values = [0, 0.05, 0.10, 0.15, 0.20]` and `speed_values = [20, 30, 40, 50, 60]` in `run_static.m`. These vectors accept any number of values. The offset sweep holds speed at `p.V`; the speed sweep holds offset at `p.e`. Curves use distinct line styles, colors, and sparse markers after the first four cases. Legends identify each value. Each case must remain below its own divergence pressure; the solver reports an error otherwise.

During an interactive session, the baseline is in `result`, offset cases are in `offset_results{j}`, and speed cases are in `speed_results{j}`. Each cell contains the complete solver output. For example, `offset_results{3}.theta` is the twist distribution for `e_values(3)`.

For calculations from another script, call `result = static_aeroelastic(p, y)` with your parameter struct and span stations. Omit `y` for 101 stations. Supply exactly one of `p.V` (speed) or `p.q` (dynamic pressure). `p.rho` is required in either case to convert pressure and speed. No symbolic or other add-on package is required.

Use SI units and radians: `b` is the root-to-tip cantilever length, `c` is chord, `e` is a signed offset in metres, `EI` and `GJ` are rigidities in N m², and `Clalpha` is per radian. If your offset is specified as a chord fraction, multiply it by `c` first. All properties and aerodynamic coefficients are assumed constant along the span. For the current experiment, bending uses `EI*h'''' = +L`, so positive lift gives positive deflection. Torsion still uses `GJ*theta'' = -M_EA`.

Corrections to the original derivation (which used `EI*h'''' = -L`):

- The root slope condition requires `C1 = -F1*sin(lambda*b)/(EI*lambda^3)`.
- The cubic term contributes `6*C3*b` to the tip second derivative, not `12*C3*b`. The final supplied `C2 = F1/(2*EI*lambda^2) + F0*b^2/(4*EI)` is nevertheless correct.
- The simplified cosine coefficient is `F1 = K0/(e*cos(lambda*b))`, including the missing `1/e`.

For the current positive-load bending equation, both `F0` and `F1` above change sign; the formulas for the integration constants retain their form.

`static_aeroelastic.m` evaluates the analytical twist and integrates the exact cantilever Green function for bending with adaptive quadrature. This is the same boundary-value solution without subtracting large `lambda^-4` terms near zero coupling. The zero-coupling limit and negative-coupling hyperbolic solution are included.

The solver returns `theta`, `theta_prime`, `theta_second`, `h`, `h_prime`, `h_second`, `h_third`, `h_fourth`, `L`, and `M_EA` at your stations. It also returns `total_lift`, `root_lift_moment` (the signed integral of `y*L`), `total_torque`, `q_div`, and `V_div`.

For positive `e*c*Clalpha`, the solver rejects pressures at or above the first divergence pressure and warns above 95% of it. The singular boundary-value operator at divergence can admit no solution or nonunique solutions depending on forcing; an infinite forced response is not universal. For nonpositive coupling, this model has no finite positive torsional divergence pressure and returns `Inf`. Large responses can invalidate the underlying small-angle, linear aerodynamic assumptions even below divergence.

Run the numerical checks with:

```sh
octave-cli --quiet --eval 'test_static_aeroelastic'
```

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
