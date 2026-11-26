# URSS 2026: Data-Driven Discovery of Fokker-Planck Equations

This repository contains the mathematical derivations, numerical solvers, and equation-discovery experiments from my 2026 Undergraduate Research Support Scheme (URSS) project at the University of Warwick, supervised by Dr Radu Cimpeanu.

**Poster:** [`poster/URSS2026_poster.pdf`](poster/URSS2026_poster.pdf)

The project asks whether a Fokker-Planck equation can be recovered directly from probability-density data by sparse regression, and how reliable that recovery remains when the density is estimated from stochastic trajectories and affected by realistic observation errors.

## Research question

For the one-dimensional stochastic differential equation

$$
dX_t=b(X_t) dt+\sigma(X_t) dW_t,
$$

the probability density $\rho(x,t)$ satisfies

$$
\frac{\partial \rho}{\partial t}
=-\frac{\partial}{\partial x}\bigl(b(x)\rho\bigr)
+\frac{1}{2}\frac{\partial^2}{\partial x^2}
\bigl(\sigma^2(x)\rho\bigr).
$$

The central question is:

> Can sparse equation identification recover the active drift and diffusion terms from sampled values of $\rho(x,t)$, and how do data generation, numerical differentiation, candidate-library design, weak-form parameters, and camera errors affect the result?

## Benchmark: Ornstein-Uhlenbeck process

The main benchmark is

$$
dX_t=-\kappa X_t dt+\sqrt{2D} dW_t,
$$

whose density satisfies the conservative Fokker-Planck equation

$$
\rho_t=\kappa \partial_x(x\rho)+D\rho_{xx}.
$$

The experiments use

$$
\kappa=D=1,
\qquad
X_0\sim\mathcal N(-2,0.5^2),
\qquad
(x,t)\in[-5,5]\times[0,3].
$$

Because the OU density and its time derivative are available analytically, the model separates errors caused by data generation, numerical differentiation, library design, and sparse regression. The finite-difference solver uses a zero-flux boundary condition on the truncated spatial domain.

## Data and identification methods

Three density sources are compared:

1. **Exact density** - analytical OU density;
2. **Finite-difference density** - numerical solution of the Fokker-Planck equation;
3. **Euler-Maruyama density** - histograms constructed from 60,000 simulated trajectories.

Two sparse-identification approaches are studied:

- **Pointwise SINDy:** numerical derivatives are computed before sparse regression;
- **Weak SINDy:** the PDE is integrated against compactly supported test functions, and integration by parts transfers derivatives from the noisy density to the smooth test functions.

The recovered model is assessed using support recovery, identified coefficients, relative coefficient error, weak regression residual, and agreement with the exact time derivative when that reference is available.

## Key results

Numbers are taken from the saved notebook outputs.

| Data | Method and library | Outcome |
| --- | --- | --- |
| Finite-difference density | Pointwise SINDy, conservative library | $\hat\kappa=0.999918$, $\hat D=0.999975$ (true values 1) |
| Finite-difference density | Pointwise SINDy, library with linearly dependent terms | Individual coefficients are not unique (0.377, 0.377, 0.623), but the equivalent coefficients of $\rho$ and $x\rho_x$ are 0.99994 and 0.99992 |
| Euler-Maruyama histograms, 60,000 paths, bin width 0.1 (`week_5.ipynb`) | Pointwise SINDy, 6-term library | Wrong support: all six candidate terms are selected, with $\hat\kappa=0.315$ and $\hat D=0.0075$ (true values 1). Weak SINDy on the same histograms ($K=1000$, 10% width) selects only the two OU terms, with $\hat\kappa=0.965$ and $\hat D=0.961$ |
| Euler-Maruyama histograms, 60,000 paths, bin width 0.2 (one dataset, seed 319; `week_7_em.ipynb`) | Weak SINDy, 25% test-function width | Correct support in 12/12 settings (weak-subdomain seeds 319, 801, 2002 and $K=100,250,500,750$) for both the 5- and 15-term libraries; relative coefficient error 0.15-1.5% |
| Same data | Weak SINDy, 10% width | Correct support in 6/12 settings (5-term library) and 0/12 (15-term library) |
| Same data | Weak SINDy, 75% width | Correct support in 0/12 settings for the 15-term library. At $K=100$ and $250$, where the 5-term library selects exactly the two OU terms, the 15-term fits to the same weak equations keep 13-14 terms with relative weak residuals 8.5-10.4 times smaller (median about 9): a small residual does not certify the PDE |
| Camera errors (clean, motion blur, localisation noise, both) | Weak SINDy, $K=500$, 25% width, both libraries | Correct support in all four conditions; identified $D$ = 1.017, 1.003, 1.039, 1.025 against camera-aware references 1.000, 0.987, 1.020, 1.007 |

![Exact, finite-difference and Euler-Maruyama densities at t = 0.5](figures/ou_density_comparison.png)

*Exact, finite-difference and Euler-Maruyama (60,000 paths) densities at t = 0.5 (`week_1_data.ipynb`).*

![Correct-support rate and median coefficient error of weak SINDy against test-function width](figures/weak_support_recovery.png)

*Weak SINDy on one Euler-Maruyama dataset. Left: correct-support rate; right: median coefficient error. Each point pools 12 settings (weak-subdomain seeds {319, 801, 2002} × {K = 100, 250, 500, 750}); the per-seed figures are in `week_7_em.ipynb`.*

![Recovered kappa and D under four camera observation conditions](figures/camera_effective_diffusion.png)

*Recovered κ and D under camera observation errors (K = 500, 25% width): the recovered κ is essentially unchanged, while the recovered D moves with the camera-aware reference (`week_9_OU_camera_errors.ipynb`).*

## Main findings

- Pointwise SINDy accurately recovers the OU equation from smooth exact and finite-difference densities.
- Pointwise differentiation strongly amplifies bin-to-bin fluctuations in Euler-Maruyama histograms. Weak integration restores the correct two-term support for a suitably chosen weak domain and candidate library.
- The number of weak equations $K$ and the support width of the test functions must be selected jointly. A small residual alone does not guarantee the correct PDE.
- Linearly dependent candidate terms can make individual coefficients non-identifiable even when the combined expression is correct. Compact conservative libraries are preferable when the structure is known.
- In the Week 9 test with $\Delta t_{\rm cam}=0.04$, $\widetilde\sigma=0.5$, $K=500$, and 25% requested full widths, Weak SINDy selects the correct OU operator support for clean, motion-blurred, localisation-only, and combined observations in both the 5- and 15-candidate libraries.
- Camera errors do not leave the observed density unchanged. In the linear-Gaussian OU setting they preserve the two-term OU structure but alter the effective diffusion coefficient. The Week 9 coefficients should therefore be compared with a camera-aware reference as well as with the underlying physical value $D=1$.

These results demonstrate robustness within the tested regime; they are not yet a universal camera-error robustness claim. Multi-seed and multi-noise-level sweeps remain important follow-up tests.

## My contribution

- Implemented the finite-difference solver with zero-flux ghost-point boundaries (`ou_fd.py`) and the Euler-Maruyama simulator and histogram-density constructor (`ou_em.py`), and validated both against the exact OU density.
- Designed and ran the identification experiments: pointwise vs weak SINDy; conservative, expanded and linearly dependent libraries; sweeps over $K$, test-function width and weak-subdomain seeds; trajectory-level camera-error models.
- Analysed the non-identifiability of the mixed library and compared recovered coefficients with a camera-aware reference based on Berglund (2010).
- Wrote the finite-difference derivation in `FD_OU/` and the poster.

Sparse regression uses [PySINDy](https://github.com/dynamicslab/pysindy) (`STLSQ`, `WeakPDELibrary`, `FiniteDifference`; references 5 and 6). Generative AI was used to assist with parts of the coding and plotting. The October and November 2026 revisions (documentation, README figures, poster corrections and repository clean-up) were made with the assistance of Claude (Anthropic).

## Repository structure

| File or folder | Purpose |
| --- | --- |
| `ou_fd.py` | Reusable finite-difference solver for the OU Fokker-Planck equation |
| `ou_em.py` | Reusable Euler-Maruyama simulator and histogram-density constructor |
| `week_1_data.ipynb` | Numerical validation of the exact, finite-difference, and Euler-Maruyama densities using `ou_fd.py` and `ou_em.py` |
| `week_5.ipynb` | Exploratory exact, finite-difference, Euler-Maruyama, and weak-form workflow |
| `week_6_Exact.ipynb` | Pointwise SINDy on the exact OU density |
| `week_6_FD.ipynb` | Pointwise SINDy on finite-difference density with several candidate libraries |
| `week_7_em.ipynb` | Weak-SINDy identification from Euler-Maruyama histograms; library, $K$, and subdomain-width comparisons |
| `week_9_OU_camera_errors.ipynb` | Trajectory-level motion blur and localisation noise followed by Weak-SINDy identification |
| `FD_OU/` | Derivation of the finite-difference scheme and zero-flux boundary treatment |
| `poster/` | URSS 2026 poster (PDF) |
| `figures/` | Figures shown in this README, exported from the saved notebook outputs |
| `requirements.txt` | Package versions used to run the notebooks |

## Suggested reading order

1. `week_1_data.ipynb`
2. `week_5.ipynb`
3. `week_6_Exact.ipynb`
4. `week_6_FD.ipynb`
5. `week_7_em.ipynb`
6. `week_9_OU_camera_errors.ipynb`

## Running the notebooks

The notebooks were run with Python 3.11.15; `requirements.txt` lists the package versions used. `ou_fd.py` uses `numpy.trapezoid`, so NumPy 2.0 or later is required. The saved notebooks use a Jupyter kernel named `urss-pysindy`; any kernel from this environment works.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt jupyterlab
jupyter lab
```

Run notebooks from the repository root so that the local modules `ou_fd.py` and `ou_em.py` can be imported. For a reproducibility check, restart the kernel and use **Run All** rather than relying on variables left from an earlier session. `week_7_em.ipynb` was re-executed from a fresh kernel with the versions in `requirements.txt` (October 2026) and reproduced its saved tables exactly.

The stochastic and weak-subdomain experiments use explicit random seeds. In `week_7_em.ipynb` the Euler-Maruyama data use seed 319 and the weak-subdomain sweeps use seeds 319, 801, and 2002. In `week_9_OU_camera_errors.ipynb` the trajectory, camera-noise, and weak-subdomain seeds are 319, 801, and 2002. A single seed gives a reproducible realisation, not an uncertainty estimate; repeated-seed statistics should be used for stronger claims.



## References

1. S. L. Brunton, J. L. Proctor, and J. N. Kutz, "Discovering governing equations from data by sparse identification of nonlinear dynamical systems," *Proceedings of the National Academy of Sciences*, 113(15), 3932-3937, 2016. [doi:10.1073/pnas.1517384113](https://doi.org/10.1073/pnas.1517384113)
2. S. H. Rudy, S. L. Brunton, J. L. Proctor, and J. N. Kutz, "Data-driven discovery of partial differential equations," *Science Advances*, 3(4), e1602614, 2017. [doi:10.1126/sciadv.1602614](https://doi.org/10.1126/sciadv.1602614)
3. D. A. Messenger and D. M. Bortz, "Weak SINDy for partial differential equations," *Journal of Computational Physics*, 443, 110525, 2021. [doi:10.1016/j.jcp.2021.110525](https://doi.org/10.1016/j.jcp.2021.110525)
4. A. J. Berglund, "Statistics of camera-based single-particle tracking," *Physical Review E*, 82, 011917, 2010. [doi:10.1103/PhysRevE.82.011917](https://doi.org/10.1103/PhysRevE.82.011917)
5. B. M. de Silva et al., "PySINDy: A Python package for the sparse identification of nonlinear dynamical systems from data," *Journal of Open Source Software*, 5(49), 2104, 2020. [doi:10.21105/joss.02104](https://doi.org/10.21105/joss.02104)
6. A. A. Kaptanoglu et al., "PySINDy: A comprehensive Python package for robust sparse system identification," *Journal of Open Source Software*, 7(69), 3994, 2022. [doi:10.21105/joss.03994](https://doi.org/10.21105/joss.03994)

## Acknowledgements

This project was supported by the University of Warwick Undergraduate Research Support Scheme (URSS) and supervised by Dr Radu Cimpeanu at the Warwick Mathematics Institute.
