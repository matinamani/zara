# Plain channel local buckling

Run the commands below from this directory. From the workspace root, run `octave-cli --quiet channel-buckling/run_channel_buckling.m` or `octave-cli --quiet channel-buckling/run_channel_minimum.m`. Generated plots and CSV data are stored in `outputs/`. Plot styling is shared via `../shared/apply_light_plot_style.m`.

Run `octave-cli --quiet run_channel_buckling.m` to plot the smaller buckling eigenvalue against `beta = l/(n*b1)` for five flange-to-web ratios `gamma = b2/b1`. The defaults are `nu = 0.5`, `beta_values = linspace(0.2, 3, 801)`, and `gamma_values = [0.1, 0.2, 0.3, 0.4, 0.5]`; edit these at the top of the runner.

`channel_buckling_coefficient(beta, gamma, nu)` returns an array with one row per beta and one column per gamma. Its optional second output is the larger eigenvalue; its optional third output is the analytical derivative of the smaller eigenvalue with respect to beta. It solves the derived two-term web / linear-flange Ritz quadratic using a rationalized smaller-root expression. No add-on packages are required. The normalization is `k = b1^2*t*sigma/(pi^2*D)`.

The runner always exports the plotted values to `outputs/channel_buckling.csv`. With a graphics toolkit it displays the curves, saves `outputs/channel_buckling.png` at the configurable `export_dpi`, and waits for Enter. Without a toolkit it reports that plotting was skipped. The numerical results are still computed and saved.

Each curve uses the smaller eigenvalue at each beta. For a member with a fixed `l/b1`, evaluate the discrete values `beta_n = l/(n*b1)` and choose the smallest resulting coefficient. The values printed as "sampled curve minimum" are minima on the plotted beta grid.

Run `octave-cli --quiet --eval 'test_channel_buckling'` to compare both quadratic roots with `eig(K,G)` and check the web-only limit `gamma = 0`, which recovers a minimum coefficient of 4 at `beta = 1`.

### Minimum over beta versus gamma

Run `octave-cli --quiet run_channel_minimum.m` for `nu = 0.5` and `gamma_values = 0:0.1:1`. This solves for the minimizing beta, prints the results, and saves `outputs/channel_buckling_minimum.csv` with columns `gamma,beta_opt,k_min,dk_dbeta`. With a graphics toolkit it plots the minimized coefficient against gamma, exports `outputs/channel_buckling_minimum.png` at 300 DPI, and waits for Enter.

Differentiate the determinant equation while holding gamma and nu fixed:

\[
C_2 k^2-C_1 k+C_0=0,
\qquad
\frac{dk}{d\beta}=\frac{C_0'-kC_1'}{C_1-2C_2k}.
\]

For `nu = 0.5`, the required coefficient derivatives are

\[
C_1'=(164+240\pi^2\gamma^3)\beta
-\frac{4+160\pi^2\gamma^3/3}{\beta^3},
\]

\[
C_0'=324\beta^3+(360+720\gamma)\beta
-\frac{40+96\pi^2\gamma^3+80\gamma}{\beta^3}
-\frac{4+160\pi^2\gamma^3/3}{\beta^5}.
\]

Stationarity requires `C0_prime - k*C1_prime = 0` on the smaller eigenvalue branch. `channel_buckling_minimum.m` brackets zeros of this analytical derivative and compares stationary candidates and interval endpoints. The search interval follows from `K(beta) = beta^2*A + beta^-2*G + C`, where `A = diag(1,81)`: if `a_min` and `a_max` are the eigenvalues of `(A,G)`, every minimizer lies between `a_max^(-1/4)` and `a_min^(-1/4)`. It therefore does not depend on the display interval in the earlier plotting script.

This calculation minimizes over continuous positive beta. For a fixed finite member, the permissible half-wave numbers still impose `beta_n = l/(n*b1)`.

Run `octave-cli --quiet --eval 'test_channel_minimum'` to check the derivatives against finite differences, verify the web-only minimum, and compare all 11 minimizing cases with a separate optimizer and a broad grid search.
