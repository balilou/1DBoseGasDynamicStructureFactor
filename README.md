# KPZ scaling of the dynamic structure factor of a non-integrable one-dimensional Bose gas

This repository contains the code supporting the work:

B. Alilou, G. Bonillo, N. Cherroret and A. Rançon  
KPZ scaling of the dynamic structure factor of a non-integrable one-dimensional Bose gas

ArXiv: [2612.12965](https://arxiv.org/abs/2612.12965)

## Content

'DSF_Lineshape.jl' contains the code that solves the self-consistent equation for the lineshape of the phonon damping rate of the non-integrable 1D Bose gas at finite temperature.  
'DSF_KPZ.jl' contains the code that computes the dynamic structure factor associated to the KPZ model from the exact Prähofer-Spohn KPZ scaling function.  
'DSF_Plots.jl' contains the code that plots the lineshape of the phonon damping rate and that computes, compares and plots the dynamic structure factor of the 1D Bose gas with its KPZ counterpart.

### The phonon damping rate

The phonon damping rate of a non-integrable 1D Bose gas at finite temperature can be written as

```math
\gamma(k,\omega) = \gamma_kf\left(\frac{|\omega|-c|k|}{\gamma_k}\right),
```

where the lineshape function $f(z)$ is normalized as $f(0) = 1$, such that $\gamma_k = \gamma(k,\omega=c|k|)$ corresponds to the on-shell damping rate with $c$ the speed of sound. The lineshape function $f(z)$ is the solution of the integral self-consistent equation given by

```math
f(z) = \frac{I_z[f]}{I_0[f]},
```

with

```math
I_z[f] = \int_0^\infty\frac{\text{d}x}{(1+x)^{3/2}}\int_{-\infty}^\infty\text{d}y\frac{f(y)}{y^2+f^2(y)}\frac{f(w_+)}{w_+^2+f^2(w_+)}+\frac{1}{2}\int_0^1\frac{\text{d}x}{(1-x)^{3/2}}\int_{-\infty}^\infty\text{d}y\frac{f(y)}{y^2+f^2(y)}\frac{f(w_-)}{w_-^2+f^2(w_-)},
```

and where

```math
w_\pm = \frac{z\pm x^{3/2}y}{(1\pm x)^{3/2}}.
```

The on-shell phonon damping rate is then given by

```math
\gamma_k = \frac{3}{4\pi m}\sqrt{\frac{I_0[f]T}{2\rho_0\xi c}}|k|^{3/2},
```

where $m$ is the Bosons mass, $T$ the temperature of the system, $\rho_0$ the mean-density of the gas, $\xi = 1/2mc$ its healing length and where we have set $k_\text{B} = \hbar = 1$.

### Numerical resolution

Let us describe the numerical method used to solve the self-consistent equation for $f(z)$. To facilitate the numerical integrations, we first introduce a few changes of variables in the expression of $I_z[f]$ before implementing it numerically.  
To begin with, the integrand of the first term of $I_z[f]$ decays slowly as $x^{-3/2}$ for $x\rightarrow\infty$. Consequently, truncating the integration domain at a finite upper cutoff may introduce a non-negligible error in the numerical evaluation of the integral. To circumvent this issue, we perform the change of variables $u = (1+x)^{-1/2}$ (changing accordingly  $w_+ = u^3z+(1-u^2)^{3/2}y$). This allows us to map the semi-infinite integration domain onto the finite interval $[0,1]$:

```math
\int_0^\infty\frac{\text{d}x}{(1+x)^{3/2}} \rightarrow 2\int_0^1\text{d}u.
```

The second term in the expression of $I_z[f]$ does not suffer from this issue, since its integration domain over $x$ is already bounded between 0 and 1. However, although the integrand is well defined over this domain, the factor $1/(1-x)^{3/2}$ diverges as $x\to 1$, leading to numerical difficulties. To circumvent this problem, we perform a change of integration variable from $y$ to $w_-$ in the inner integral using the expression of $w_-$ to write $y=(z-(1-x)^{3/2}w_-)/x^{3/2}$. One can then show that $J(x) = J(1-x)$, where

```math
J(x) = \frac{1}{(1-x)^{3/2}}\int_{-\infty}^\infty\text{d}y\frac{f(y)}{y^2+f^2(y)}\frac{f(w_-)}{w_-^2+f^2(w_-)}
```

denotes the integrand of the second term with respect to $x$. This symmetry implies that the contributions from the intervals $[0,1/2]$ and $[1/2,1]$ are identical. We can therefore replace the integration over the full interval $[0,1]$ by twice the integration over $[0,1/2]$, thereby avoiding the numerical singularity at $x=1$.  
With these two changes of variables, the integral equation for $f(z)$ is now readily amenable to numerical solution. To accurately resolve the peaks of the $y$ integrands in both terms of $I_z[f]$, we split the integration domain into three subintervals by introducing integration boundaries around the peak locations, $y = 0$ and $w_\pm = 0$. We then use a tanh–sinh quadrature scheme to perform the numerical integrations.  
The procedure consists of choosing an initial guess $f_0(z)$, and then iteratively updating it according to $f_n(z)=(1-\eta) f_{n-1}(z)+\eta I_z[f_{n-1}]/I_0[f_{n-1}]$ until convergence is reached. Here, $\eta$ is a mixing parameter introduced to ensure the convergence of the iterative scheme. We set $\eta=1/2$ in our calculations. The iteration is terminated when the relative difference between two successive iterates, $|f_n(z)-f_{n-1}(z)|/f_{n-1}(z)$, falls below a prescribed tolerance of $10^{-5}$ at every point of the numerical $z$-grid.  
As initial conditions for the iteration, we have considered both Gaussian and Lorentzian profiles with different widths, and verified that all of them converge to the same solution. We have also checked the robustness of our results by varying both the numerical integration parameters and the initial conditions, finding that the results remain stable to within $10^{-5}$.

The numerical solution for $f(z)$ is shown in the image below. Its values can be found in the 'f_Bose1D.txt' data file of the repository. This solution also yields $I_0[f] = 5.63$.

![](fz.svg)

### The KPZ scaling function

Within the 1D Kardar-Parisi-Zhang model with stationary initial conditon, the correlation function $C(x,t)$ of the height field $h(x,t)$ scales as

```math
C(x,t) = \langle(h(x,t)-h(0,0)-t\langle\partial_th\rangle)^2\rangle \propto t^{2/3}g(\text{const.}\cdot x/t^{2/3}),~~~~~~\text{ as }x,t\rightarrow\infty,
```

where $g(y)$ is a universal scaling function. The slope-slope correlator $S(x,t)$ of the model is connected to the latter by

```math
S_\text{KPZ}(x,t) = \langle\partial_xh(x,t)\partial_xh(0,0)\rangle = \frac12\partial_x^2C(x,t),
```

which leads to the definition of the KPZ scaling function

```math
f_\text{KPZ}(y) = \frac14g''(y),
```

which is positive definite and has integral normalized to one.  
The exact form of this scaling function has been computed by Prähofer and Spohn in the reference work: [M. Prähofer and H. Spohn, Exact Scaling Functions for One-Dimensional Stationary KPZ Growth, J. Stat. Phys. **115**, 255
(2004)](https://link.springer.com/article/10.1023/B:JOSS.0000019810.21828.fc). Tabulated values are publicly avialable and can be found in the 'gy-deriv.txt' file of the repository.  
From the data of $g''(y)$, one can compute the KPZ scaling function $f(y)$, which is represented in the figure below.

![](f_KPZ(y).svg)

This plot is to be compared with the figure 3 of the work of Prähofer and Spohn. One can also check that the scaling function obeys the properties $\int f_\text{KPZ}(y) \text{d}y = 1$ and $\int f_\text{KPZ}(y)y^2 \text{d}y = 0.510523$.  
We now define the Fourier transform of the KPZ scaling function as

```math
\hat f_\text{KPZ}(k) = 2\int_0^\infty\cos(ky)f_\text{KPZ}(y)\text{d}y.
```

This new representation can also be computed numerically and is illustrated in the figure below.

![](fk_KPZ(k).svg)

This plot is to be compared with the figure 4 of the work of Prähofer and Spohn.  
From the definition of $\hat f_\text{KPZ}(k)$, one can introduce a new scaling function, denoted $\mathring{f}(\omega)$, that we define as

```math
\mathring{f}(\omega) = \int_{-\infty}^\infty\text{d}t~e^{i\omega t}\hat f_\text{KPZ}(|t|^{2/3}),
```

such that the Fourier representation of the slope-slope correlator, also refered to as the dynamical structure function, $S_\text{KPZ}(k,\omega)$ can be expressed as

```math
S_\text{KPZ}(k,\omega) = \int_{-\infty}^\infty\text{d}x\int_{-\infty}^\infty\text{d}t~e^{i(\omega t-kx)}S_\text{KPZ}(x,t) = \frac{1}{\lambda|k|^{3/2}}\mathring{f}\left(\frac{\omega}{\lambda|k|^{3/2}}\right)
```

where $\lambda$ is a problem-dependent rescaling parameter.

### Dynamic structure factor

At finite temperature, the dynamic structure factor of a non-integrable 1D Bose gas is given by

```math
S(k,\omega) = \frac{T\rho_0}{\gamma_kmc^2}\mathcal{S}\left(\frac{|\omega|-c|k|}{\gamma_k}\right),
```

where

```math
\mathcal{S}(z) = \frac{f(z)}{z^2+f^2(z)}.
```

Since $f(0) = 1$, we also have $\mathcal{S}(0) = 1$. This invites us to define a normalized version of the KPZ dynamic structure function for comparison that we simply take as

```math
\mathcal{S}_\text{KPZ}(z) = \frac{\mathring{f}(rz)}{\mathring{f}(0)},
```

such that $\mathcal{S}_\text{KPZ}(0) = 1$ as well. Here, $r$ is the rescaling parameter given by the ratio of the prefactor of the on-shell damping rate $\gamma_k$ with $\lambda$. The values for this function can be found in the 'S_KPZ.txt' file of the repository.  
we are now in measure of computing $\mathcal{S}(z)$ from the numerical solution of the lineshape function $f(z)$ and compare it with its KPZ counterpart $\mathcal{S}_\text{KPZ}(z)$ obtained from the exact KPZ scaling function. We fix the value of $r$ such that both curves have the same width at half-maximum, yielding $r = 0.54$. The resulting plot is presented below.

![](Sz.svg)
