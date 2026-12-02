# Time and Momentum Resolved Tunneling Spectroscopy of Floquet Dynamics

![Python](https://img.shields.io/badge/Python-Scientific%20Computing-blue)
![Method](https://img.shields.io/badge/Method-ED%20%2F%20tDMRG%20%2B%20TDVP-brightgreen)
![Library](https://img.shields.io/badge/Library-TeNPy-orange)
![Physics](https://img.shields.io/badge/Physics-Floquet%20%2F%20Hubbard%20%2F%20CDW-purple)
![Status](https://img.shields.io/badge/Status-Research-lightgrey)

This repository contains a numerical implementation of a **time- and momentum-resolved tunneling spectroscopy protocol**. The protocol measures the quasi-instantaneous energy spectrum of periodically driven quantum systems, including the transient regime while the drive is switched on, beyond the high-frequency limit, and without reconstructing the full two-time Green's function.

> **L. Q. Silveira and A. E. Feiguin**, *Time and Momentum Resolved Tunneling Spectroscopy of Floquet dynamics*, [arXiv:2608.26270](https://arxiv.org/abs/2608.26270) (2026).
> Data and scripts: Zenodo, [10.5281/zenodo.24697623](https://doi.org/10.5281/zenodo.24697623).

---

## Overview

Periodic driving can engineer effective Hamiltonians and stabilize states of matter that have no equilibrium counterpart. Most treatments rely on the high-frequency (Floquet–Magnus) expansion, which describes only the time-averaged dynamics. They say nothing about the **transient regime** during the onset of the drive, which is the regime that ultrafast experiments such as tr-ARPES access.

Two obstacles make this regime hard to reach numerically:

1. Resolving the spectrum in both time **and** momentum usually requires tracking the dynamics of all eigenstates. This is infeasible beyond small systems.
2. Away from equilibrium, the imaginary part of the retarded Green's function is not guaranteed to be positive, so the usual density-of-states interpretation breaks down.

This code implements an **extended tunneling spectroscopy** protocol instead. A non-interacting probe wire is weakly coupled to the sample, and the spectrum is read directly from the probe's momentum distribution. Each bias voltage is an independent simulation, so the energy scan is *inherently parallel*. The method scales to large systems and needs no knowledge of the instantaneous eigenbasis. The measured signal is an occupation, so it is **non-negative by construction**.

## Floquet background

For $H(t+T) = H(t)$, Floquet's theorem gives solutions $|\Psi_\alpha(t)\rangle = e^{-i\varepsilon_\alpha (t-t_0)}|\Phi_\alpha(t)\rangle$ with $|\Phi_\alpha(t+T)\rangle = |\Phi_\alpha(t)\rangle$. The quasi-energies $\varepsilon_\alpha$ are defined only up to multiples of $\Omega = 2\pi/T$, which produces **Floquet replicas** of the bands. For a tight-binding chain driven by a Peierls phase $A(t) = A_0\sin(\Omega t)$, the Jacobi–Anger identity gives the leading-order band

$$\epsilon_{\text{eff}}(k) = -2J\,\mathcal{J}_0(A_0)\cos k + \mathcal{O}(1/\Omega),$$

so the hopping is renormalized to $J_{\text{eff}} = J\mathcal{J}_0(A_0)$. The band collapses (**dynamical localization**) at the zeros of $\mathcal{J}_0$.

## The protocol

A one-dimensional sample $H_\mathcal{S}(t)$ is coupled to an auxiliary non-interacting probe chain held at bias voltage $V_g$:

$$H_{\mathcal{P}} = V_g \sum_{i=1}^{L} d_i^\dagger d_i, \qquad
H_{\mathcal{T}}(t) = g(t) \sum_{i=1}^{L} \left( c_i^\dagger d_i + \text{h.c.} \right).$$

The tunneling amplitude follows a **normalized Gaussian envelope** centred on the probing time $t_\text{p}$:

$$g(t) = \frac{g_0}{\sqrt{2\pi\sigma^2}}\, e^{-(t - t_\text{p})^2/2\sigma^2}.$$

The sample starts in a state of interest and the probe starts empty, $|\Psi(t_0)\rangle = |\psi(t_0)\rangle\otimes|0\rangle$. To first order in $H_\mathcal{T}$, the probe's momentum distribution is

$$n(k,V_g,t_\text{p}) = \frac{1}{L}\sum_{i,j} e^{ik(i-j)}\langle d_i^\dagger(t)\, d_j(t)\rangle,$$

$$\langle d_i^\dagger(t) d_j(t)\rangle = -i\int_{t_0}^{t}\! d\tau \int_{t_0}^{t}\! d\tau'\, g(\tau)g(\tau')\, e^{iV_g(\tau'-\tau)}\, G^<_{ij}(\tau,\tau'),$$

which has the structure of the time-resolved photoemission signal. In practice, an **equal-time** correlator on the probe is measured at each time step. No two-time correlator is computed.

Scanning $V_g$ maps out the energy axis, and shifting $t_\text{p}$ maps out the time axis.

- For $\sigma\Omega \gg 1$, the protocol resolves the **quasi-energy (Floquet) spectrum**.
- For $\sigma\Omega \ll 1$, it resolves the **instantaneous spectrum** of $H_\mathcal{S}(t_\text{p})$.

This tradeoff is the *time–energy uncertainty principle*.

## Results and animations

The animations below shows $n(k, V_g, t)$ as the probing pulses $g(t)$ sweep across the drive $A(t)$.

### 1. Floquet replicas in a gapless chain (Fig. 3a): [`ED/`](ED/)

Tight-binding chain ($\Delta = 0$) at three-quarter filling, driven by a Gaussian-envelope pulse $A(t) = A_0 e^{-t^2/2\delta^2}\sin(\Omega t)$ with $(A_0, \Omega, \delta) = (3, 2, 5)$.

![Floquet replicas](ED/floquet-band.gif)

### 2. Inter-band excitations in the ionic chain (Fig. 3b): [`ED/`](ED/)

Ionic model at half filling,

$$H = -J\sum_j \left(e^{-iA(t)} c_j^\dagger c_{j+1} + \text{h.c.}\right) + \Delta\sum_j (-1)^j n_j,$$

with $\Delta = 2$ and $(A_0, \Omega, \delta) = (3, 2, 2)$. The instantaneous bands are $\epsilon^\pm(k,t) = \pm\sqrt{\Delta^2 + [2J\cos(k - A(t))]^2}$.

![Gapped ionic chain](ED/gapped.gif)

### 3. Dynamical localization (Fig. 4): [`ED/`](ED/)

Fully filled tight-binding chain under a hyperbolic ramp, $A(t) = \tfrac{A_0}{2}[1 + \tanh((t-t_0)/\delta)]\sin(\Omega t)$, with $(A_0, \Omega, \delta) = (2.40482\ldots, 2, 15)$. The amplitude is tuned to the first zero of $\mathcal{J}_0$.

![Dynamical localization](ED/dynamical-localization.gif)

### 4. Driven Hubbard model (Figs. 5–6): [`Hubbard/`](Hubbard/)

$$H(t) = -J\sum_{j,\sigma}\left(e^{-iA(t)}c_{j\sigma}^\dagger c_{j+1\sigma} + \text{h.c.}\right) + U\sum_j\left(n_{j\uparrow}-\tfrac12\right)\left(n_{j\downarrow}-\tfrac12\right),$$

at half filling with $U/J = 10$, $A(t) = \Theta(t)A_0\sin(\Omega t)$, $A_0 = 1$, $t_\text{p} = 7.5$, and $t_\text{max} = 15$.

![Driven Hubbard model](Hubbard/Hubbard.gif)

### 5. In-gap band in the driven CDW insulator (Fig. 7): [`tV-chain/`](tV-chain/)

$$H = -J\sum_j\left(e^{-iA(t)}c_j^\dagger c_{j+1} + \text{h.c.}\right) + V\sum_j\left(n_j-\tfrac12\right)\left(n_{j+1}-\tfrac12\right),$$

at half filling with $V/J = 5$, $A_0 = 1.5$, and $t_\text{p} = 7.5$.

![Driven t-V chain](tV-chain/tV-chain.gif)

## Repository structure

```
.
├── ED/                                  # Exact diagonalization, non-interacting models (Figs. 3–4)
│   ├── Floquet bands.ipynb              # Tight-binding chain, Gaussian-envelope drive (Fig. 3a)
│   ├── Gapped.ipynb                     # Ionic chain Δ = 2, inter-band excitations (Fig. 3b)
│   ├── Dynamical Localization.ipynb     # tanh-ramped drive at the first zero of J_0 (Fig. 4)
│   ├── Plotting.ipynb                   # Multi-panel figures and GIFs from the saved .npz spectra
│   ├── floquet-band.gif
│   ├── gapped.gif
│   └── dynamical-localization.gif
├── Cluster/                             # tDMRG/TDVP scripts (TeNPy) + SLURM submission files
│   ├── spinful.py                       # Driven Hubbard model + probe: spectra n(k, V_g, t)
│   ├── spinless.py                      # Driven t–V chain + probe: spectra n(k, V_g, t)
│   ├── afm_drive.py                     # Driven Hubbard model without probe: O_AFM(t), n_D(t)
│   ├── cdw_drive.py                     # Driven t–V chain without probe: O_CDW(t), n_DW(t)
│   └── submit-{spinful,spinless,afm,cdw}.sh
├── Hubbard/                             # Fig. 5–6 plotting + animation
│   ├── Plotting.ipynb
│   └── Hubbard.gif
├── tV-chain/                            # Fig. 7 plotting + animation
│   ├── Plotting.ipynb
│   └── tV-chain.gif
├── Finite temperature/                  # Fig. 8: finite-T spectral function
│   ├── ak.dat
│   └── plotting.ipynb
├── Time_and_Momentum_Resolved_Tunneling_Spectroscopy_of_Floquet_dynamics.pdf
└── LICENSE.txt
```

## Usage

### Exact diagonalization

The ED notebooks in [`ED/`](ED/) are self-contained: open each one and run it from top to bottom. They save the time-resolved spectra as `.npz` files. [`ED/Plotting.ipynb`](ED/Plotting.ipynb) then builds the paper figures and the animations from those files.

### tDMRG spectra (cluster)

[`spinless.py`](Cluster/spinless.py) and [`spinful.py`](Cluster/spinful.py) evolve the sample plus probe with TDVP after a DMRG ground-state search. The energy grid ($200$ values of $V_g \in [-10, 10]$) is split across a SLURM job array. Each array task handles one slice of $V_g$ values and, for each one, records the equal-time probe correlator at every time step. The paper's runs use a bond dimension of $\chi = 300$ and keep the truncation error below $10^{-5}$.

```bash
# spinless: t–V chain
python spinless.py <task_id> <n_jobs> <omega_dir> <corr_dir> <L> <V> <A0> <Omega> <filling>

# spinful: Hubbard model
python spinful.py <task_id> <n_jobs> <omega_dir> <corr_dir> <L> <U> <V> <A0> <Omega> <filling>
```

| Argument | Meaning |
|---|---|
| `task_id`, `n_jobs` | 1-based index and total number of partitions of the $V_g$ grid |
| `omega_dir`, `corr_dir` | Output directories for the bias slices and the probe correlators |
| `L` | Sample length (the probe has the same length) |
| `U`, `V` | On-site (spinful only) and nearest-neighbour interaction |
| `A0`, `Omega` | Drive amplitude and frequency, $A(t) = A_0\sin(\Omega t)$ |
| `filling` | Sample filling: $0.5$ is half filling for spinless fermions, $1.0$ for spinful fermions |

```bash
sbatch Cluster/submit-spinless.sh
sbatch Cluster/submit-spinful.sh
```

Each submit script groups the array into parameter combinations, with `n_jobs` consecutive tasks covering the $V_g$ partitions of one combination. Before submitting, edit `L`, `U0`/`V0`, `filling`, the parameter lists, the array size (`combos × n_jobs`) and the conda environment path to match your setup. Results are written as

```
results_id<job>/results_L{L}_..._A{A}_w{w}_n{n}/omegas/omega_<i>.npy                  # bias slice i
results_id<job>/results_L{L}_..._A{A}_w{w}_n{n}/correlations/correlation-low_<i>.npy  # (N_Vg, N_t, L, L) probe correlator
```

### Order parameters (cluster)

[`afm_drive.py`](Cluster/afm_drive.py) and [`cdw_drive.py`](Cluster/cdw_drive.py) evolve the driven sample without a probe. They record the order parameters shown in the middle rows of Figs. 5 and 7: the staggered magnetization and doublon density, $O_\text{AFM}$ and $n_D$, or the CDW order and domain-wall density, $O_\text{CDW}$ and $n_\text{DW}$. Each array task handles one $(A_0, \Omega)$ point:

```bash
python afm_drive.py <L> <N_t> <t_max> <J> <U> <A0_list> <Omega_list> <task_idx> <job_id> <label>
python cdw_drive.py <L> <N_t> <t_max> <J> <V> <A0_list> <Omega_list> <task_idx> <job_id> <label>

sbatch Cluster/submit-afm.sh
sbatch Cluster/submit-cdw.sh
```

`A0_list` and `Omega_list` are comma-separated values. The script maps `task_idx` to the pair `(A_idx, omega_idx) = divmod(task_idx, N_omega)`. Output goes to `results/<job_id>/*.npz`, and the last task to finish assembles the $(A_0, \Omega)$ grid.

### Post-processing

[`Hubbard/Plotting.ipynb`](Hubbard/Plotting.ipynb) and [`tV-chain/Plotting.ipynb`](tV-chain/Plotting.ipynb) do the post-processing for the cluster runs:

1. Concatenate the $V_g$ slices.
2. Fourier transform the probe correlator into $n(k, V_g; t)$.
3. Apply light Gaussian smoothing.
4. Overlay the order-parameter time series.
5. Produce the multi-panel figures and the animations.

Both notebooks expect the spectrum run directories (`results_L{L}_U{U}_V{V}_A{A}_w{w}_n{n}` or `results_L{L}_V{V}_A{A}_w{w}_n{n}`) and the order-parameter job folder next to the notebook. Rename or move the SLURM output accordingly, and set the job-folder name in the loading cell.

## Requirements

```
python >= 3.9
numpy
scipy
matplotlib
joblib
physics-tenpy      # DMRG / TDVP (Cluster/ scripts only)
pillow             # writing GIF animations
```

## Citation

```bibtex
@article{Silveira2026FloquetSpectroscopy,
  title   = {Time and Momentum Resolved Tunneling Spectroscopy of Floquet dynamics},
  author  = {Silveira, Lucas Q. and Feiguin, Adrian E.},
  journal = {arXiv preprint arXiv:2608.26270},
  year    = {2026},
  eprint  = {2608.26270},
  archivePrefix = {arXiv},
  primaryClass  = {cond-mat.str-el}
}

@misc{Silveira2026FloquetZenodo,
  title   = {Time and Momentum Resolved Tunneling Spectroscopy of Floquet dynamics},
  author  = {Queiroz Silveira, Lucas and Feiguin, Adrian},
  year    = {2026},
  doi     = {10.5281/zenodo.24697623},
  publisher = {Zenodo}
}
```

## Acknowledgments

We thank K. Zawadzki, M. A. Sentef, A. Shilcusky, P. Weinberg, G. Delfino and E. Habjan for valuable discussions. Computational resources were provided by Northeastern University's Explorer Cluster at the Massachusetts Green High Performance Computing Center (MGHPCC). This work was supported by the U.S. Department of Energy, Office of Basic Energy Sciences, under Award Number DE-SC0022311.

## Contact

**Lucas Queiroz Silveira**, Physics Department, Northeastern University

- silveira.luc@northeastern.edu

## License

MIT. See [LICENSE.txt](LICENSE.txt).
