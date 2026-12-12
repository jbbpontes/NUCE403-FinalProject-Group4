#!/usr/bin/env python3
from pathlib import Path
import argparse
import csv
import numpy as np
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COMPONENTS = ('fuel', 'coolant', 'moderator', 'reflector', 'isothermal')
STATES = ('ARI', 'ARO')
LEVELS = ('low', 'HFP', 'high')
QUANTITIES = ('keff', 'reactivity')

T_low = 793.15 # K
T_avg = 893.15 # K
T_high = 993.15 # K

# Replace None with (T_low, T_HFP, T_high), in K, for each component.
# For a common temperature offset, (negative offset, 0, positive offset)
# is also valid if you set TEMPERATURES_ARE_OFFSETS = True.
TEMPERATURES = {
    'fuel':       (T_low, T_avg, T_high),
    'coolant':    (T_low, T_avg, T_high),
    'moderator':  (T_low, T_avg, T_high),
    'reflector':  (T_low, T_avg, T_high),
    'isothermal': (T_low, T_avg, T_high),
}
TEMPERATURES_ARE_OFFSETS = False
# Optional overrides if ARI/ARO use different temperatures:
# e.g. ('ARI', 'fuel'): (800, 900, 1000)
TEMPERATURE_OVERRIDES = {}

HFP_FILES = {
    'ARI': 'ARI/statepoint_525_ARI_HFP.h5',
    'ARO': 'ARO/statepoint_625_ARO_HFP.h5',
}


def get_temperature(state, component, delta_t):
    vals = TEMPERATURE_OVERRIDES.get((state, component), TEMPERATURES[component])
    if vals is None:
        if delta_t is None:
            raise ValueError(f'Set TEMPERATURES[{component!r}] or provide --delta-t (K).')
        vals = (-delta_t, 0., delta_t)
        offsets = True
    else:
        offsets = TEMPERATURES_ARE_OFFSETS
    t = np.asarray(vals, dtype=float)
    if t.shape != (3,) or not np.all(np.isfinite(t)) or not np.all(np.diff(t) > 0):
        raise ValueError(f'{state}/{component}: expected three increasing temperatures, got {vals}')
    if offsets:
        if not np.isclose(t[1], 0):
            raise ValueError(f'{state}/{component}: the HFP offset must be zero.')
    elif np.any(t <= 0):
        raise ValueError(f'{state}/{component}: absolute temperatures must be positive.')
    return t, offsets


def find_statepoint(root, state, component, level):
    folder = root / state / (f't_{component}' if state == 'ARI' else component)
    matches = sorted(folder.glob(f'statepoint*{state}_{component}_{level}.h5'))
    if len(matches) != 1:
        raise RuntimeError(f'Expected exactly one statepoint in {folder} for {level}, found: {matches}')
    return matches[0]


def read_keff(path):
    # OpenMC statepoint k_combined = [mean k_eff, standard deviation].
    with h5py.File(path, 'r') as f:
        k, sigma = np.asarray(f['k_combined'][()], dtype=float)
    if not np.isfinite(k) or not np.isfinite(sigma) or k <= 0 or sigma <= 0:
        raise ValueError(f'Invalid k_eff or uncertainty in {path}: {k}, {sigma}')
    return k, sigma


def weighted_fit(t, y, sigma):
    # Center at HFP for numerical conditioning. np.polyfit uses 1/sigma,
    # because it squares the weighted residuals internally.
    x = t - t[1]
    (slope, intercept), cov = np.polyfit(x, y, 1, w=1/sigma, cov='unscaled')
    slope_sd = np.sqrt(cov[0, 0])
    residual = (y - (slope*x + intercept)) / sigma
    chi2 = float(np.sum(residual**2))
    return slope, intercept, slope_sd, chi2


def plot_fit(ax, result, quantity):
    t = result['t']
    if quantity == 'keff':
        y, sy = result['k'], result['sk']
        slope, intercept, slope_sd, _ = result['fit_k']
        y_label = r'$k_{\mathrm{eff}}$'
        fit_label = f'dk/dT = {slope:.3e} ± {slope_sd:.1e} K$^{{-1}}$'
    else:
        y, sy = result['rho'] * 1e5, result['srho'] * 1e5
        slope, intercept, slope_sd = np.asarray(result['fit_rho'][:3]) * 1e5
        y_label = r'$\rho$ (pcm)'
        fit_label = f'α = {slope:.3f} ± {slope_sd:.3f} pcm/K'
    fit_t = np.linspace(t[0], t[-1], 200)
    ax.plot(fit_t, slope * (fit_t - t[1]) + intercept, '--', color='0.35', label='Weighted linear fit')
    ax.errorbar(t, y, yerr=sy, fmt='o', color='tab:blue', capsize=4, label='OpenMC ± 1σ', zorder=3)
    ax.set_xlabel('Temperature change from HFP (K)' if result['offsets'] else 'Temperature (K)')
    ax.set_ylabel(y_label)
    ax.set_xticks(t)
    ax.ticklabel_format(axis='y', style='plain', useOffset=False)
    ax.grid(alpha=0.25)
    ax.text(0.04, 0.96, fit_label, transform=ax.transAxes, va='top', fontsize=9,
            bbox=dict(facecolor='white', edgecolor='none', alpha=0.85))
    ax.margins(y=0.30)


def save_figure(fig, path):
    for suffix in ('.png', '.pdf'):
        fig.savefig(path.with_suffix(suffix), dpi=300)
    plt.close(fig)


def plot_state(state, results, out, quantity):
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), constrained_layout=True)
    for ax, result in zip(axes.flat, results):
        plot_fit(ax, result, quantity)
        ax.set_title(result['component'].capitalize())
    axes.flat[5].axis('off')
    handles, labels = axes.flat[0].get_legend_handles_labels()
    axes.flat[5].legend(handles, labels, loc='center', frameon=False)
    fig.suptitle(f'{state} — temperature dependence of ' + (r'$k_{\mathrm{eff}}$' if quantity == 'keff' else 'reactivity'), fontsize=17)
    save_figure(fig, out / f'{state}_{quantity}')


def plot_component(component, results, out):
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.5), sharex='col')
    for state, column in zip(STATES, axes.T):
        result = results[state]
        for quantity, ax in zip(QUANTITIES, column):
            plot_fit(ax, result, quantity)
        column[0].set_title(state)
        column[0].set_xlabel('')
        temperatures = result['t']
        tick_labels = [np.format_float_positional(t, trim='-') for t in temperatures]
        column[1].set_xticks(temperatures, tick_labels)

    fig.suptitle(component.capitalize(), fontsize=17)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=2, frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    save_figure(fig, out / component)


def write_csv(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path.cwd(), help='Directory containing ARI/ and ARO/')
    parser.add_argument('--delta-t', type=float, help='Common symmetric temperature change (K), for unspecified temperatures')
    parser.add_argument('--out', type=Path, default=None, help='Output directory; default: ROOT/results')
    args = parser.parse_args()
    if args.delta_t is not None and (not np.isfinite(args.delta_t) or args.delta_t <= 0):
        parser.error('--delta-t must be positive and finite')
    root = args.root.resolve()
    out = args.out or root / 'results'
    try:
        temperatures = {(s, c): get_temperature(s, c, args.delta_t) for s in STATES for c in COMPONENTS}
    except ValueError as e:
        parser.error(str(e))
    out.mkdir(parents=True, exist_ok=True)
    points, coefficients = [], []
    results = {s: [] for s in STATES}
    for state in STATES:
        hfp = root / HFP_FILES[state]
        baseline = read_keff(hfp)
        for component in COMPONENTS:
            t, offsets = temperatures[state, component]
            files = [find_statepoint(root, state, component, 'low'), hfp,
                     find_statepoint(root, state, component, 'high')]
            k, sk = np.asarray([read_keff(files[0]), baseline, read_keff(files[2])]).T
            rho = 1 - 1/k
            srho = sk/k**2
            fit_k = weighted_fit(t, k, sk)
            fit_rho = weighted_fit(t, rho, srho)
            results[state].append(dict(component=component, t=t, offsets=offsets, k=k, sk=sk,
                                       rho=rho, srho=srho, fit_k=fit_k, fit_rho=fit_rho))
            for i, level in enumerate(LEVELS):
                points.append(dict(state=state, component=component, level=level,
                    temperature_K=t[i], temperature_type='offset_from_HFP' if offsets else 'absolute',
                    keff=k[i], keff_sd=sk[i], rho_pcm=rho[i]*1e5, rho_sd_pcm=srho[i]*1e5,
                    statepoint=str(files[i].relative_to(root))))
            coefficients.append(dict(state=state, component=component,
                dk_dT_per_K=fit_k[0], dk_dT_sd_per_K=fit_k[2],
                alpha_pcm_per_K=fit_rho[0]*1e5, alpha_sd_pcm_per_K=fit_rho[2]*1e5,
                alpha_from_k_slope_at_HFP_pcm_per_K=fit_k[0]/k[1]**2*1e5,
                chi2_keff=fit_k[3], chi2_rho=fit_rho[3], dof=1))
    for state in STATES:
        for quantity in QUANTITIES:
            plot_state(state, results[state], out, quantity)
    component_out = out / 'components'
    component_out.mkdir(exist_ok=True)
    for i, component in enumerate(COMPONENTS):
        plot_component(component, {state: results[state][i] for state in STATES}, component_out)
    write_csv(out / 'reactivity_coefficients.csv', coefficients)
    write_csv(out / 'statepoint_data.csv', points)
    print(f'\n{"Component":<14} {"ARI (pcm/K)":>24} {"ARO (pcm/K)":>24}')
    for i, component in enumerate(COMPONENTS):
        values = []
        for state in STATES:
            m, _, sm, _ = results[state][i]['fit_rho']
            values.append(f'{m*1e5:+.4f} ± {sm*1e5:.4f}')
        print(f'{component.capitalize():<14} {values[0]:>24} {values[1]:>24}')
    print(f'\nResults saved to {out.resolve()}')
    print('Uncertainties assume independent low/HFP/high simulations within each fit.')
    print('Coefficients sharing an HFP run may be correlated; do not combine their uncertainties as independent.')


if __name__ == '__main__':
    main()
