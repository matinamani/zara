# Plain channel local buckling

Run the command below from this directory. From the workspace root, run `octave-cli --quiet channel-buckling/run_channel_minimum.m`. Generated plots and CSV data are stored in `outputs/`. Plot styling is shared via `../shared/apply_light_plot_style.m`.

`channel_buckling_coefficient(beta, gamma, nu)` returns an array with one row per beta and one column per gamma. Its optional second output is the larger eigenvalue; its optional third output is the analytical derivative of the smaller eigenvalue with respect to beta. It solves the derived two-term web / linear-flange Ritz quadratic using a rationalized smaller-root expression. No add-on packages are required. The normalization is `k = b1^2*t*sigma/(pi^2*D)`.

### Minimum over beta versus gamma

Run `octave-cli --quiet run_channel_minimum.m` for `nu = 0.5` and `gamma_values = 0:0.1:1`. This solves for the minimizing beta, prints the results, and saves `outputs/channel_buckling_minimum.csv` with columns `gamma,beta_opt,k_min,dk_dbeta`. With a graphics toolkit it plots the minimized coefficient against gamma, labels each point with its value, exports `outputs/channel_buckling_minimum.png` at the configurable `export_dpi` (default 300), and waits for Enter. Without a toolkit the numerical results are still computed and saved.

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

Stationarity requires `C0_prime - k*C1_prime = 0` on the smaller eigenvalue branch. `channel_buckling_minimum.m` brackets zeros of this analytical derivative and compares stationary candidates and interval endpoints. The search interval follows from `K(beta) = beta^2*A + beta^-2*G + C`, where `A = diag(1,81)`: if `a_min` and `a_max` are the eigenvalues of `(A,G)`, every minimizer lies between `a_max^(-1/4)` and `a_min^(-1/4)`.

This calculation minimizes over continuous positive beta. For a fixed finite member, the permissible half-wave numbers still impose `beta_n = l/(n*b1)`.
