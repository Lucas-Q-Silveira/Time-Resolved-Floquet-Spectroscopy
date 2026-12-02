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


class tV_chain(CouplingMPOModel):

    def init_sites(self, model_params):

        conserve = model_params.get('conserve', 'N')

        lat_site = site.FermionSite(conserve=conserve)

        return lat_site

    def init_lattice(self, model_params):

        L = model_params.get('L', 10)
        bc_MPS = model_params.get('bc_MPS', 'finite')
        bc = model_params.get('bc', 'open')

        lat = Chain(L, site=self.init_sites(model_params), bc=bc, bc_MPS=bc_MPS)

        return lat

    def init_terms(self, model_params):

        L = model_params.get('L', 10)

        J = model_params.get('J', 1.0)
        V = model_params.get('V', 0.0)

        self.add_coupling(-J, 0, 'Cd', 0, 'C', [1], plus_hc=True)

        # Nearest-neighbor interaction
        self.add_coupling(V, 0, 'N', 0, 'N', [1], plus_hc=False)

        # Particle-hole symmetric chemical potential (open boundaries)
        mu_V = np.full(L, -V)
        mu_V[0] += 0.5 * V
        mu_V[-1] += 0.5 * V
        self.add_onsite(mu_V, 0, 'N')


def drive(A0, omega, times):
    return A0 * np.sin(omega * times)


def nn_correlation(psi):

    O = psi.correlation_function('N', 'N')

    return O.real


def cdw_order(C):
    """From C[..., i, j] = <n_i n_j> return <n_i> - 1/2, m_stag and O_CDW (leading axes kept)."""

    L = C.shape[-1]
    stag = (-1.0) ** np.arange(L)

    # For spinless fermions n_i^2 = n_i, so the diagonal is <n_i>
    n = np.einsum('...ii->...i', C)
    dn = n - 0.5

    # Staggered density  m = (2/L) sum_i (-1)^i (<n_i> - 1/2)   -> +-1 for a perfect CDW
    m_stag = 2.0 / L * dn @ stag

    # O^2 = (4/L^2) sum_ij (-1)^(i+j) <(n_i - 1/2)(n_j - 1/2)>   -> 1 for a perfect CDW
    dd = C - 0.5 * n[..., :, None] - 0.5 * n[..., None, :] + 0.25
    O2 = 4.0 / L**2 * np.einsum('i,...ij,j->...', stag, dd, stag)
    O_cdw = np.sqrt(np.clip(O2, 0.0, None))

    return dn, m_stag, O_cdw


def DMRG(psi_init, model, dmrg_params):

    eng = dmrg.TwoSiteDMRGEngine(psi_init, model, dmrg_params)
    E0, psi_gs = eng.run()

    print(f"DMRG convergence: {eng.is_converged()}")

    return E0, psi_gs


def TDVP(psi_init, model, tdvp_params):

    tdvp_engine = tdvp.TwoSiteTDVPEngine(psi_init, model, tdvp_params)
    tdvp_engine.run()

    return tdvp_engine.psi, tdvp_engine.trunc_err.eps


def CDW_dynamics(times, A, psi_init, model_params_init, tdvp_params, tag=''):

    model_params = model_params_init.copy()

    L = model_params['L']
    J0 = model_params.get('J', 1.0)

    C = np.zeros((len(times), L, L))
    eps_t = np.zeros(len(times))
    chi_t = np.zeros(len(times), dtype=int)

    psi = psi_init.copy()

    for ti, t in enumerate(times):

        C[ti, :, :] = nn_correlation(psi)

        model_params['J'] = J0 * np.exp(1j * A[ti])

        model = tV_chain(model_params)

        psi, eps = TDVP(psi, model, tdvp_params)

        eps_t[ti] = eps
        chi_t[ti] = max(psi.chi)

        if ti % 10 == 0:
            print(f"[{tag}] Time step = {t:.2f}/{times[-1]:.2f}, eps = {eps:.2e}, chi = {max(psi.chi)}", flush=True)

    return C, eps_t, chi_t


def plot_results(out_dir):

    files = sorted(glob.glob(os.path.join(out_dir, '*_A*_w*.npz')))

    if not files:
        print(f"No result files found in {out_dir}.")
        return

    data = [np.load(f) for f in files]

    A0_list = data[0]['A0_list']
    omega_list = data[0]['omega_list']
    N_A, N_omega = len(A0_list), len(omega_list)

    if len(data) != N_A * N_omega:
        print(f"Only {len(data)}/{N_A * N_omega} (A0, omega) points found in {out_dir}, skipping plot.")
        return

    times = data[0]['times']
    L = int(data[0]['L'])
    V = float(data[0]['V'])
    N_t = len(times)

    # Assemble [A0, omega, t] grids
    O_cdw = np.zeros((N_A, N_omega, N_t))
    m_stag = np.zeros((N_A, N_omega, N_t))
    max_eps = np.zeros((N_A, N_omega))
    max_chi = np.zeros((N_A, N_omega), dtype=int)

    for d in data:
        iA, iw = int(d['A_idx']), int(d['omega_idx'])
        O_cdw[iA, iw] = d['O_cdw']
        m_stag[iA, iw] = d['m_stag']
        max_eps[iA, iw] = np.max(d['eps_t'])
        max_chi[iA, iw] = np.max(d['chi_t'])

    base = os.path.join(out_dir, os.path.basename(files[0]).rsplit('_A', 1)[0])

    np.savez(base + "_grid.npz",
             O_cdw=O_cdw, m_stag=m_stag, max_eps=max_eps, max_chi=max_chi,
             times=times, A0_list=A0_list, omega_list=omega_list, L=L, V=V)

    # ---------- Figure 1: O_CDW(t) and |m_stag|(t), rows = A0, columns = omega ----------
    c1, c2 = '#2a6fdb', '#d9822b'

    fig, axes = plt.subplots(N_A, N_omega, figsize=(2.4 * N_omega, 2.0 * N_A),
                             sharex=True, sharey=True, constrained_layout=True, squeeze=False)

    for iA, A0 in enumerate(A0_list):
        for iw, om in enumerate(omega_list):
            ax = axes[iA, iw]
            ax.plot(times, O_cdw[iA, iw], color=c1, lw=1.5, label=r'$\sqrt{O^2_{\rm CDW}}$')
            ax.plot(times, np.abs(m_stag[iA, iw]), color=c2, lw=1.5, ls='--', label=r'$|m_{\rm stag}|$')
            ax.set_ylim(0, 1.05)
            ax.grid(alpha=0.25, lw=0.6)
            if iA == 0:
                ax.set_title(rf'$\omega = {om:g}$')
            if iw == 0:
                ax.set_ylabel(rf'$A_0 = {A0:g}$')
            if iA == N_A - 1:
                ax.set_xlabel(r'$t\,[1/J_0]$')

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside lower center', ncols=2, frameon=False)
    fig.suptitle(rf'CDW order, $L={L},\ V={V:g}$')

    fig.savefig(base + "_order_vs_time.png", dpi=150, bbox_inches='tight')
    plt.close(fig)

    # ---------- Figure 2: final-time O_CDW over the (omega, A0) plane ----------
    fig, ax = plt.subplots(figsize=(6, 4), constrained_layout=True)

    cs = ax.pcolormesh(omega_list, A0_list, O_cdw[:, :, -1],
                       shading='nearest', cmap='viridis', vmin=0, vmax=1)

    fig.colorbar(cs, ax=ax, label=r'$\sqrt{O^2_{\rm CDW}}(t_{\max})$')
    ax.set_xlabel(r'$\omega / J_0$')
    ax.set_ylabel(r'$A_0$')
    ax.set_title(rf'$L={L},\ V={V:g},\ t_{{\max}}={times[-1]:g}$')

    fig.savefig(base + "_final_order.png", dpi=150, bbox_inches='tight')
    plt.close(fig)

    print(f"Saved plots to {base}_order_vs_time.png and {base}_final_order.png")


if __name__ == '__main__':

    # Re-plot an existing run: python cdw_drive.py plot results/<job_id>
    if sys.argv[1] == 'plot':
        plot_results(sys.argv[2])
        sys.exit(0)

    L = int(sys.argv[1])

    N_t = int(sys.argv[2])
    t_max = float(sys.argv[3])

    J0 = float(sys.argv[4])
    V = float(sys.argv[5])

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
    out_name = os.path.join(out_dir, f"cdw_{label}_L{L}_V{V:.2f}_A{A_idx:02d}_w{omega_idx:02d}")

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
        'V': V,
        'bc_MPS': 'finite',
        'bc': 'open',
        'conserve': 'N',
    }

    model = tV_chain(model_parameter)

    s_filling = 0.5

    N_occ = int(s_filling * L)

    state = ['full'] * N_occ + ['empty'] * (L - N_occ)

    np.random.seed(42)
    np.random.shuffle(state)

    psi_init = MPS.from_product_state(model.lat.mps_sites(), state, bc=model.lat.bc_MPS)

    E0, psi_gs = DMRG(psi_init, model, dmrg_params)

    sample_occ = psi_gs.expectation_value('N')

    print(f"L = {L}, J = {J0:.2f}, V = {V:.2f}")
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
    print("-> Starting CDW time evolution...")
    print(flush=True)

    tag = f"A0={A0_val:g}, w={omega_val:g}"
    A_t = drive(A0_val, omega_val, times)

    C, eps_t, chi_t = CDW_dynamics(times, A_t, psi_gs, model_parameter, tdvp_params, tag=tag)

    dn, m_stag, O_cdw = cdw_order(C)

    print()
    print('=' * 50)
    print("CDW calculation completed.")
    print("C shape:", C.shape)
    print("Max truncation error:", np.max(eps_t))
    print("Max bond dimension:", np.max(chi_t))
    print(f"O_CDW:  t=0 -> {O_cdw[0]:.4f},  t_max -> {O_cdw[-1]:.4f}")

    np.savez(
        out_name + ".npz",
        C=C,                    # (N_t, L, L)  <n_i n_j>(t)
        dn=dn,                  # (N_t, L)     <n_i>(t) - 1/2
        m_stag=m_stag,          # (N_t,)
        O_cdw=O_cdw,            # (N_t,)
        A_t=A_t,                # (N_t,)
        eps_t=eps_t,            # (N_t,) truncation error per step
        chi_t=chi_t,            # (N_t,) max bond dimension per step
        times=times,
        A0_val=A0_val, A_idx=A_idx, A0_list=A0_list,
        omega_val=omega_val, omega_idx=omega_idx, omega_list=omega_list,
        E0=E0,
        L=L, J=J0, V=V, N_t=N_t, t_max=t_max, dt=dt,
        chi_max_tdvp=tdvp_params['trunc_params']['chi_max'],
        svd_min_tdvp=tdvp_params['trunc_params']['svd_min'],
    )

    print(f"Saved data to {out_name}.npz")

    # Whichever task finishes last assembles the (A0, omega) grid and plots it
    plot_results(out_dir)
