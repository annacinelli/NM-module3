import os
import numpy as np
import matplotlib.pyplot as plt
from blocking import blocking_with_k_blocks
from jackknife import jackknife_secondary_estimate
from utils import read_analyzed_scalars


def plot_scalar_vs_eta_squared(observable_name, ylabel):
    """
    Plotta l'osservabile scalare in funzione di eta² con barre d'errore.

    Parameters:
        observable_name (str): Nome dell’osservabile come appare nel file analizzato
        ylabel (str): Etichetta da usare sull’asse y
    """
    analyzed_file = os.path.abspath(os.path.join(os.path.dirname(__file__), "../data-analysis/analyzed_results"))
    data = read_analyzed_scalars(analyzed_file)

    eta2 = []
    values = []
    errors = []

    for row in data:
        if row[2] == observable_name:
            eta = float(row[1])
            mean = float(row[3])
            err = float(row[4])

            eta2.append(eta**2)
            values.append(mean)
            errors.append(err)

    plt.errorbar(eta2, values, yerr=errors, fmt='o', capsize=3, label=observable_name)
    plt.xlabel(r"$\eta^2$")
    plt.ylabel(ylabel)
    plt.title(f"{ylabel} vs $\eta^2$")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.show()



# -----------------------------------------------------------------------------


def plot_estimated_error_vs_k(data, k_min=2, k_max=50, func=lambda x: x,
                              secondary=False, primary_functions=None,
                              secondary_function=None):
    """
    Plotta la deviazione standard stimata della media campionaria in funzione di k.
    Se secondary = False → blocking, altrimenti (se True) jackknife.
    Ritorna il primo k dove l'errore si stabilizza (entro 1% relativo).
    """
    ks = []
    devst_means = []

    if not secondary:
        for k in range(k_min, k_max + 1):
            try:
                _, error = blocking_with_k_blocks(data, k, func=func)
                ks.append(k)
                devst_means.append(error)
            except ValueError:
                continue
    else:
        for k in range(k_min, k_max + 1):
            try:
                _, error = jackknife_secondary_estimate(data, primary_functions, secondary_function, k)
                ks.append(k)
                devst_means.append(error)
            except ValueError:
                continue

    # stima della saturazione
    k_saturazione = None
    for i in range(1, len(devst_means)):
        delta = abs(devst_means[i] - devst_means[i - 1])
        if devst_means[i - 1] != 0:
            rel_delta = delta / abs(devst_means[i - 1])
            if rel_delta < 0.01:
                k_saturazione = ks[i]
                break

    plt.figure(figsize=(7, 4))
    plt.plot(ks, devst_means, marker=',')
    plt.xlabel("Numero di blocchi k")
    plt.ylabel("Deviazione standard stimata della media campionaria")
    plt.title("Deviazione standard vs k")
    plt.grid(True)
    plt.show()

    return k_saturazione
