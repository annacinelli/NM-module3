# si stima tau_exp nel caso peggiore: per betahtomega nei due casi di studio e come variabile y^2,
# basta cambiare la cartella da analizzare e la posizione nei files di y^2

import os, re, numpy as np, matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from collections import defaultdict
from numpy.fft import fft, ifft
from utils import find_file_paths_interactive, update_tau_exp_file

# modello in input alla funzione di fit per stimare il tempo caratteristico tau_exp
def exp_decay(tau, A, tau_exp):
    return A * np.exp(-tau / tau_exp)


# calcolo dell'autocorrelazione normalizzata
def autocorrelation_function(x, max_lag):

    x = np.asarray(x)
    N = len(x)

    if max_lag >= N:
        raise ValueError("max_lag deve essere minore della lunghezza della serie.")

    x = x - np.mean(x)

    f = fft(x, n=2*N)
    acf = np.real(ifft(f * np.conjugate(f)))[:max_lag]
    acf /= acf[0]

    return acf


def stima_tau_exp_media_acf(data_dir, max_lag = None):

    # l'utente sceglie gli Nt che vuole e le versioni dei files che vuole analizzare
    file_paths, _ = find_file_paths_interactive(data_dir)

    # raggruppa i path per valore di Nt
    gruppi_per_Nt = defaultdict(list)

    for path in file_paths:
        match = re.search(r"Nt(\d+)_eta", os.path.basename(path))
        if match:
            Nt = int(match.group(1))
            gruppi_per_Nt[Nt].append(path)

    Nt_values = []
    tau_exp_values = []

    plt.figure(figsize=(7, 5))

    for Nt in sorted(gruppi_per_Nt.keys()):
        paths = gruppi_per_Nt[Nt]
        acf_list = []

        for path in paths:
            data = np.loadtxt(path, skiprows=1)
            y2 = data[:, 2]

            # imposta max_lag se non specificato
            if max_lag is None:
                max_lag_local = (len(y2)-1)/2
            else:
                max_lag_local = min(max_lag, (len(y2) - 1)/2) # controllo

            acf = autocorrelation_function(y2, max_lag_local)
            acf_list.append(acf)

        # calcola media delle autocorrelazioni
        acf_array = np.array(acf_list)
        acf_mean = np.mean(acf_array, axis=0)
        lags = np.arange(len(acf_mean))

        # fit per tau_exp
        try:
            popt, _ = curve_fit(exp_decay, lags, acf_mean, p0=(1.0, 100.0))
            _, tau_exp = popt
            tau_exp = int(round(tau_exp))
        except RuntimeError:
            print(f"Fit fallito per Nt = {Nt}, si salta.")
            continue

        print(f"→ Nt = {Nt} → τ_exp = {tau_exp} (media su {len(paths)} run)\n")

        Nt_values.append(Nt)
        tau_exp_values.append(tau_exp)

        plt.semilogx(lags, acf_mean, '--', label=f"Nt = {Nt} ")

    plt.xlabel(r'$\tau$', fontsize=14)
    plt.ylabel(r'$C(\tau)$', fontsize=14)
    plt.title('Autocorrelazione $C(\\tau)$ per ogni $Nt$', fontsize=14)
    plt.legend(fontsize=11)
    plt.grid(True)
    plt.tick_params(labelsize=12)
    plt.tight_layout()
    plt.show()

    return Nt_values, tau_exp_values


def plot_tau_exp_vs_Nt(Nt_vals, tau_exp_vals):
    """
    Plotta tau_exp in funzione di Nt in scala log-log, e fitta con a * Nt^z per stimare z
    """
    Nt_vals = np.array(Nt_vals)
    tau_exp_vals = np.array(tau_exp_vals)

    # fit log-log: log(tau) = log(a) + z * log(Nt)
    logNt = np.log(Nt_vals)
    logTau = np.log(tau_exp_vals)
    coeffs = np.polyfit(logNt, logTau, deg=1)  # coeffs[0] = z, coeffs[1] = log(a)
    # deg = grado del polinomio con cui fare il fit, restituisce l'array di coefficienti

    z = coeffs[0]
    a = np.exp(coeffs[1])

    # fit
    Nt_fit = np.linspace(min(Nt_vals), max(Nt_vals), 200)
    tau_fit = a * Nt_fit**z

    plt.figure(figsize=(6.5, 5))
    plt.loglog(Nt_vals, tau_exp_vals, 'o', markerfacecolor='none',
           markeredgecolor='blue', label=r'Dati $\tau_{\mathrm{exp}}$', markersize=6)
    plt.loglog(Nt_fit, tau_fit, '--', label=fr'Fit: $\sim {a:.2f} \cdot Nt^{{{z:.3f}}}$')

    plt.xlabel(r'$Nt$', fontsize=14)
    plt.ylabel(r'$\tau_{\mathrm{exp}}$', fontsize=14)
    plt.title(r'$\tau_{\mathrm{exp}} \sim Nt^z$', fontsize=14)
    plt.legend(fontsize=12)
    plt.grid(True, which='both', ls=':')
    plt.tight_layout()
    plt.show()

    return z, a




if __name__ == "__main__":

    data_dir = "../data-generation/results-tau-exp/thermodinamics"

    Nt_vals, tau_exp_vals = stima_tau_exp_media_acf(data_dir, max_lag=100000)
    update_tau_exp_file(Nt_vals, tau_exp_vals, "tau_exp_results_thermodinamics.txt")

    z, a = plot_tau_exp_vs_Nt(Nt_vals, tau_exp_vals)
    print(f"Fit τ_exp ≈ a * Nt^z: a ≈ {a:.3f}, z ≈ {z:.3f}")
