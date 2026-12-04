# Rectangular plate under a linear stress gradient

This project computes critical stresses using the requested one-, two-, and three-term transverse Ritz approximations. It creates no plots and uses no add-on packages.

From the workspace root, run:

```sh
octave-cli --quiet plate-buckling/run_plate_buckling.m
```

The runner uses `phi = l/b = 1`, `n = 1`, and `nu = 0.25`. It evaluates `beta = phi/n = 1` and prints the smallest positive `k` for the one-, two-, and three-term approximations side by side. The next row gives `sigma_cr` as a multiplier of `D/(t*b^2)`. Fill all of `E`, `t`, and `b` to also obtain the corresponding stresses in Pa and MPa.

## Loading and boundary conditions

Compression is positive and tension is negative, as requested:

\[
\sigma_{xx}(y)=-\sigma\left(1-\frac{2y}{b}\right),\qquad \sigma>0.
\]

At `y=0` the stress is `-sigma` (tension); at `y=b` it is `+sigma` (compression). The distribution varies with `y`, not `x`. The same axial stress field applies across the plate and at both loaded ends.

The edges `x=0,l` and `y=0` are simply supported; `y=b` is free. The trial functions are

\[
w=Y(y)\sin\frac{n\pi x}{l},\qquad
Y=\sum_{j=1}^{m}a_j\left(\frac{y}{b}\right)^j,\quad m=1,2,3.
\]

They satisfy the required zero displacements. The simply supported moment condition at `y=0` and the free-edge moment/shear conditions are natural conditions of the energy formulation; a finite Ritz approximation need not satisfy them pointwise. These are Ritz estimates, not exact plate solutions.

## Energy and matrices

Let `z=y/b`, `D=E*t^3/[12*(1-nu^2)]`, and define

\[
q=\left(\frac{n\pi b}{l}\right)^2=\frac{\pi^2}{\beta^2},\qquad
\lambda=\frac{\sigma t b^2}{D}=\pi^2k.
\]

For compression-positive stress, the potential energy is

\[
PE=\frac{lD}{4}\int_0^b\left[(Y'')^2
-2\nu\left(\frac{n\pi}{l}\right)^2YY''
+\left(\frac{n\pi}{l}\right)^4Y^2
+2(1-\nu)\left(\frac{n\pi}{l}\right)^2(Y')^2\right]dy
-\frac{\sigma lt}{4}\left(\frac{n\pi}{l}\right)^2
\int_0^b\left(\frac{2y}{b}-1\right)Y^2dy.
\]

This follows the classical plate bending and prestress-energy formulation in the [MIT Plates and Shells lecture notes, section 4.3.4](https://ocw.mit.edu/courses/2-081j-plates-and-shells-spring-2007/1bd32d641a2b41ca518591d981405393_lecturenote.pdf).

Exact integration of the polynomial basis gives

\[
PE=\frac{Dlq}{4b^3}\,\mathbf a^T(\mathbf S-\lambda\mathbf G)\mathbf a,
\qquad \det(\mathbf S-\lambda\mathbf G)=0,
\]

with the full three-term matrices

\[
\mathbf S=\begin{bmatrix}
2(1-\nu)+q/3&2-3\nu+q/4&2-4\nu+q/5\\
2-3\nu+q/4&4/q+8/3-4\nu+q/5&6/q+3-5\nu+q/6\\
2-4\nu+q/5&6/q+3-5\nu+q/6&12/q+18/5-6\nu+q/7
\end{bmatrix},
\]

\[
\mathbf G=\begin{bmatrix}
1/6&3/20&2/15\\
3/20&2/15&5/42\\
2/15&5/42&3/28
\end{bmatrix}.
\]

For one or two terms take the upper-left `1x1` or `2x2` blocks. In general,

\[
S_{ij}=\frac{i(i-1)j(j-1)}{q(i+j-3)}
+\frac{2ij}{i+j-1}-\nu(i+j)+\frac{q}{i+j+1},
\qquad G_{ij}=\frac{i+j}{(i+j+1)(i+j+2)}.
\]

The first term in `S_ij` is zero if either index equals 1; do not evaluate its otherwise singular denominator in that case.

## Critical stress for each approximation

One term gives the explicit result

\[
\boxed{\sigma_{\mathrm{cr},1}^{(n)}=
\frac{D}{t}\left[2\left(\frac{n\pi}{l}\right)^2
+\frac{12(1-\nu)}{b^2}\right]}.
\]

For two terms define

\[
T=5q+200-60\nu+\frac{1200}{q},
\qquad
Q=\frac{q^2}{240}+\left(\frac{13}{45}-\frac{7\nu}{30}\right)q
+\frac83-\frac{4\nu}{3}-\nu^2+\frac{8(1-\nu)}q.
\]

The positive root is

\[
\boxed{\sigma_{\mathrm{cr},2}^{(n)}=
\frac{D}{tb^2}\left[\sqrt{T^2+3600Q}-T\right]}.
\]

For three terms, select the smallest positive root of the displayed `3x3` determinant:

\[
\boxed{\sigma_{\mathrm{cr},3}^{(n)}=
\frac{D}{tb^2}\min\{\lambda>0:\det(\mathbf S-\lambda\mathbf G)=0\}}.
\]

For each term count the member's critical stress is the minimum over the permissible positive integer `n`. Negative eigenvalues describe the reversed load direction and are excluded; their absolute values must not be used. The solver uses a symmetric reciprocal eigenproblem to handle the indefinite geometric matrix reliably.

## Reusable function

```octave
[k_cr, signed_roots, modes] = plate_buckling_coefficient(beta, nu, terms);
```

`beta` can be a vector; outputs have one row per beta. `terms` is 1, 2, or 3. `modes{j}` contains the normalized polynomial amplitudes for the lowest positive root. Convert to dimensional stress with `sigma_cr = k_cr*pi^2*D/(t*b^2)`.
