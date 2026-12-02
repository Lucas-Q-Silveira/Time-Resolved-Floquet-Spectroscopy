import os
import sys
import glob

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from tenpy.networks import site
from tenpy.models.lattice import Chain
from tenpy.networks.mps import MPS
from tenpy.models.model import CouplingMPOModel
from tenpy.algorithms import dmrg, tdvp


class Hubbard(CouplingMPOModel):

    def init_sites(self, model_params):

        cons_N = model_params.get('cons_N', 'N')
        cons_Sz = model_params.get('cons_Sz', 'Sz')

        lat_site = site.SpinHalfFermionSite(cons_N=cons_N, cons_Sz=cons_Sz)

        return lat_site

    def init_lattice(self, model_params):

        L = model_params.get('L', 10)
        bc_MPS = model_params.get('bc_MPS', 'finite')
        bc = model_params.get('bc', 'open')

        lat = Chain(L, site=self.init_sites(model_params), bc=bc, bc_MPS=bc_MPS)

        return lat

    def init_terms(self, model_params):

        J = model_params.get('J', 1.0)
        U = model_params.get('U', 0.0)

        # Hopping within the sample
        self.add_coupling(-J, 0, 'Cdu', 0, 'Cu', [1], plus_hc=True)
        self.add_coupling(-J, 0, 'Cdd', 0, 'Cd', [1], plus_hc=True)

        # Onsite interaction in the sample
        self.add_onsite(U, 0, 'NuNd')

        # Particle-hole symmetric chemical potential
        mu_U = -0.5 * U
        self.add_onsite(mu_U, 0, 'Nu')
        self.add_onsite(mu_U, 0, 'Nd')


def drive(A0, omega, times):
    return A0 * np.sin(omega * times)


def measure(psi):
    """Return <Sz_i Sz_j> (L, L) and <n_up,i n_down,i> (L,)."""

    SzSz = psi.correlation_function('Sz', 'Sz')
    D = psi.expectation_value('NuNd')

    return SzSz.real, D.real


def afm_order(SzSz, D):
    """From SzSz[..., i, j] and D[..., i] return M_AFM and the total double occupancy d (leading axes kept).

    M_AFM = sqrt| (1/L^2) sum_ij (-1)^(i+j) <Sz_i Sz_j> |   -> 1/2 for a perfect Neel state
    d     = sum_i <n_up,i n_down,i>
    """

    L = SzSz.shape[-1]
    stag = (-1.0) ** np.arange(L)

    M2 = np.einsum('i,...ij,j->...', stag, SzSz, stag) / L**2
    M_afm = np.sqrt(np.abs(M2))

    d = D.sum(axis=-1)

    return M_afm, d


def DMRG(psi_init, model, dmrg_params):

    eng = dmrg.TwoSiteDMRGEngine(psi_init, model, dmrg_params)
    E0, psi_gs = eng.run()

    print(f"DMRG convergence: {eng.is_converged()}")

    return E0, psi_gs


def TDVP(psi_init, model, tdvp_params):

    tdvp_engine = tdvp.TwoSiteTDVPEngine(psi_init, model, tdvp_params)
    tdvp_engine.run()

    return tdvp_engine.psi, tdvp_engine.trunc_err.eps


def AFM_dynamics(times, A, psi_init, model_params_init, tdvp_params, tag=''):

    model_params = model_params_init.copy()

    L = model_params['L']
    J0 = model_params.get('J', 1.0)

    SzSz = np.zeros((len(times), L, L))
    D = np.zeros((len(times), L))
    eps_t = np.zeros(len(times))
    chi_t = np.zeros(len(times), dtype=int)

    psi = psi_init.copy()

    for ti, t in enumerate(times):

        # measure the evolving state before stepping
        SzSz[ti], D[ti] = measure(psi)

        model_params['J'] = J0 * np.exp(1j * A[ti])

        model = Hubbard(model_params)

        psi, eps = TDVP(psi, model, tdvp_params)

        eps_t[ti] = eps
        chi_t[ti] = max(psi.chi)

        if ti % 10 == 0:
            print(f"[{tag}] Time step = {t:.2f}/{times[-1]:.2f}, eps = {eps:.2e}, chi = {max(psi.chi)}", flush=True)

    return SzSz, D, eps_t, chi_t


def plot_results(out_dir):

    files = sorted(glob.glob(os.path.join(out_dir, '*_A*_w*.npz')))

    if not files:
        print(f"No result files found in {out_dir}.")
        return

    try:
        data = [np.load(f) for f in files]
        A0_list = data[0]['A0_list']
        omega_list = data[0]['omega_list']
    except Exception as e:
        # Another task may still be writing its file
        print(f"Could not read all result files yet ({e}), skipping plot.")
        return

    N_A, N_omega = len(A0_list), len(omega_list)

    if len(data) != N_A * N_omega:
        print(f"Only {len(data)}/{N_A * N_omega} (A0, omega) points found in {out_dir}, skipping plot.")
        return

    times = data[0]['times']
    L = int(data[0]['L'])
    U = float(data[0]['U'])
    N_t = len(times)

    # Assemble [A0, omega, t] grids
    M_afm = np.zeros((N_A, N_omega, N_t))
    d = np.zeros((N_A, N_omega, N_t))
    max_eps = np.zeros((N_A, N_omega))
    max_chi = np.zeros((N_A, N_omega), dtype=int)

    for f in data:
        iA, iw = int(f['A_idx']), int(f['omega_idx'])
        M_afm[iA, iw] = f['M_afm']
        d[iA, iw] = f['d']
        max_eps[iA, iw] = np.max(f['eps_t'])
        max_chi[iA, iw] = np.max(f['chi_t'])

    base = os.path.join(out_dir, os.path.basename(files[0]).rsplit('_A', 1)[0])

    np.savez(base + "_grid.npz",
             M_afm=M_afm, d=d, max_eps=max_eps, max_chi=max_chi,
             times=times, A0_list=A0_list, omega_list=omega_list, L=L, U=U)

    # Double occupancy per site, so it shares the [0, 0.5] axis with M_AFM
    d_site = d / L

    # ---------- Figure 1: M_AFM(t) and d(t)/L, rows = A0, columns = omega ----------
    c1, c2 = '#2a6fdb', '#d9822b'

    fig, axes = plt.subplots(N_A, N_omega, figsize=(2.4 * N_omega, 2.0 * N_A),
                             sharex=True, sharey=True, constrained_layout=True, squeeze=False)

    for iA, A0 in enumerate(A0_list):
        for iw, om in enumerate(omega_list):
            ax = axes[iA, iw]
            ax.plot(times, M_afm[iA, iw], color=c1, lw=1.5, label=r'$M_{\rm AFM}$')
            ax.plot(times, d_site[iA, iw], color=c2, lw=1.5, ls='--', label=r'$d/L$')
            ax.set_ylim(0, 0.55)
            ax.grid(alpha=0.25, lw=0.6)
            if iA == 0:
                ax.set_title(rf'$\omega = {om:g}$')
            if iw == 0:
                ax.set_ylabel(rf'$A_0 = {A0:g}$')
            if iA == N_A - 1:
                ax.set_xlabel(r'$t\,[1/J_0]$')

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside lower center', ncols=2, frameon=False)
    fig.suptitle(rf'AFM order, $L={L},\ U={U:g}$')

    fig.savefig(base + "_order_vs_time.png", dpi=150, bbox_inches='tight')
    plt.close(fig)

    # ---------- Figure 2: final-time M_AFM and d/L over the (omega, A0) plane ----------
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)

    cs = axes[0].pcolormesh(omega_list, A0_list, M_afm[:, :, -1],
                            shading='nearest', cmap='viridis', vmin=0, vmax=0.5)
    fig.colorbar(cs, ax=axes[0], label=r'$M_{\rm AFM}(t_{\max})$')

    cs = axes[1].pcolormesh(omega_list, A0_list, d_site[:, :, -1],
                            shading='nearest', cmap='magma', vmin=0)
    fig.colorbar(cs, ax=axes[1], label=r'$d(t_{\max})/L$')

    for ax in axes:
        ax.set_xlabel(r'$\omega / J_0$')
        ax.set_ylabel(r'$A_0$')

    fig.suptitle(rf'$L={L},\ U={U:g},\ t_{{\max}}={times[-1]:g}$')

    fig.savefig(base + "_final_order.png", dpi=150, bbox_inches='tight')
    plt.close(fig)

    print(f"Saved plots to {base}_order_vs_time.png and {base}_final_order.png")


if __name__ == '__main__':

    # Re-plot an existing run: python afm_drive.py plot results/<job_id>
    if sys.argv[1] == 'plot':
        plot_results(sys.argv[2])
        sys.exit(0)

    L = int(sys.argv[1])

    N_t = int(sys.argv[2])
    t_max = float(sys.argv[3])

    J0 = float(sys.argv[4])
    U = float(sys.argv[5])

    # Comma-separated lists, e.g. "0.5,1.0,1.5"
    A0_list = np.array([float(x) for x in sys.argv[6].split(',')])
    omega_list = np.array([float(x) for x in sys.argv[7].split(',')])

    task_idx = int(sys.argv[8])

    job_id = sys.argv[9]
    label = sys.argv[10]

    N_A, N_omega = len(A0_list), len(omega_list)

    if not 0 <= task_idx < N_A * N_omega:
        sys.exit(f"task_idx = {task_idx} out of range: expected 0..{N_A * N_omega - 1} "
                 f"(N_A = {N_A}, N_omega = {N_omega}). Check --array in the submit script.")

    # task_idx -> (A0, omega):  A_idx is the slow index, omega_idx the fast one
    A_idx, omega_idx = divmod(task_idx, N_omega)
    A0_val = A0_list[A_idx]
    omega_val = omega_list[omega_idx]

    times = np.linspace(0, t_max, N_t)
    dt = times[1] - times[0]

    out_dir = os.path.join('results', job_id)
    os.makedirs(out_dir, exist_ok=True)
    out_name = os.path.join(out_dir, f"afm_{label}_L{L}_U{U:.2f}_A{A_idx:02d}_w{omega_idx:02d}")

    dmrg_params = {
        'mixer': True,
        'max_E_err': 1.e-6,
        'trunc_params': {
            'chi_max': 300,
            'svd_min': 1.e-6,
        },
    }

    tdvp_params = {
        'N_steps': 1,
        'dt': dt,
        'trunc_params': {
            'chi_max': 600,
            'svd_min': 1.e-6,
        },
    }

    model_parameter = {
        'L': L,
        'J': J0,
        'U': U,
        'bc_MPS': 'finite',
        'bc': 'open',
        'cons_N': 'N',
        'cons_Sz': 'Sz',
    }

    model = Hubbard(model_parameter)

    # Half filling, Sz = 0
    N_up = L // 2
    N_down = L - N_up

    state = ['up'] * N_up + ['down'] * N_down

    np.random.seed(42)
    np.random.shuffle(state)

    psi_init = MPS.from_product_state(model.lat.mps_sites(), state, bc=model.lat.bc_MPS)

    E0, psi_gs = DMRG(psi_init, model, dmrg_params)

    sample_occ = psi_gs.expectation_value('Ntot')

    print(f"L = {L}, J = {J0:.2f}, U = {U:.2f}")
    print("Occupation per site: ", np.mean(sample_occ))
    print("Bond dimension:", psi_gs.chi)
    print('=' * 50)
    print()

    f_s = 1.0 / dt
    f_drive = omega_val / (2 * np.pi)

    print(f'Time step              dt    = {dt:.6f}')
    print(f'Sampling frequency   f_s     = {f_s:.6f}  (omega_s = {2*np.pi*f_s:.6f})')
    if f_drive > 0:
        print(f'Drive frequency      f_drive = {f_drive:.6f}  (omega   = {omega_val:.6f})')
        print(f'Samples per drive period     = {f_s / f_drive:.3f}')
        if f_s > 2 * f_drive:
            print(f'Nyquist satisfied: f_s = {f_s:.4f} > 2 f_drive = {2*f_drive:.4f}')
        else:
            print(f'Nyquist VIOLATED: f_s = {f_s:.4f} <= 2 f_drive = {2*f_drive:.4f} (aliasing)')
    else:
        print('omega = 0: no drive (A(t) = 0)')

    print('=' * 50)
    print()

    print(f"task {task_idx}/{N_A * N_omega - 1}:  "
          f"A0 index = {A_idx}/{N_A - 1} (A0 = {A0_val:g}),  "
          f"omega index = {omega_idx}/{N_omega - 1} (omega = {omega_val:g})")
    print()
    print("-> Starting AFM time evolution...")
    print(flush=True)

    tag = f"A0={A0_val:g}, w={omega_val:g}"
    A_t = drive(A0_val, omega_val, times)

    SzSz, D, eps_t, chi_t = AFM_dynamics(times, A_t, psi_gs, model_parameter, tdvp_params, tag=tag)

    M_afm, d = afm_order(SzSz, D)

    print()
    print('=' * 50)
    print("AFM calculation completed.")
    print("SzSz shape:", SzSz.shape)
    print("Max truncation error:", np.max(eps_t))
    print("Max bond dimension:", np.max(chi_t))
    print(f"M_AFM:  t=0 -> {M_afm[0]:.4f},  t_max -> {M_afm[-1]:.4f}")
    print(f"d/L:    t=0 -> {d[0] / L:.4f},  t_max -> {d[-1] / L:.4f}")

    np.savez(
        out_name + ".npz",
        SzSz=SzSz,              # (N_t, L, L)  <Sz_i Sz_j>(t)
        D=D,                    # (N_t, L)     <n_up,i n_down,i>(t)
        M_afm=M_afm,            # (N_t,)
        d=d,                    # (N_t,)       total double occupancy
        A_t=A_t,                # (N_t,)
        eps_t=eps_t,            # (N_t,) truncation error per step
        chi_t=chi_t,            # (N_t,) max bond dimension per step
        times=times,
        A0_val=A0_val, A_idx=A_idx, A0_list=A0_list,
        omega_val=omega_val, omega_idx=omega_idx, omega_list=omega_list,
        E0=E0,
        L=L, J=J0, U=U, N_t=N_t, t_max=t_max, dt=dt,
        chi_max_tdvp=tdvp_params['trunc_params']['chi_max'],
        svd_min_tdvp=tdvp_params['trunc_params']['svd_min'],
    )

    print(f"Saved data to {out_name}.npz")

    # Whichever task finishes last assembles the (A0, omega) grid and plots it
    plot_results(out_dir)
