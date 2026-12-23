#!/usr/bin/env python3
"""Studio del transiente iniziale, separatamente alle due temperature."""
import argparse
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

BASE = Path(__file__).resolve().parent.parent / "results"
BETA = {"thermodynamics": 5.0, "spectrum": 10.0}


def read_run(path, beta):
    """Controllo metadati, completamento e regolarità dei salvataggi."""
    with path.open() as f:
        meta = dict(item.split("=", 1) for item in f.readline().lstrip("# ").split())
        if (meta["data_layout"] != "thermo_primary_v1"
                or meta["update_unit"] != "cycle"
                or int(meta["Nth"]) != 0
                or float(meta["beta_hw"]) != beta):
            raise ValueError("Non è una serie di termalizzazione in cicli completi")
        footer = {}

        def rows():
            for line in f:
                if line.startswith("#"):
                    if "completed=" in line:
                        footer.update(item.split("=", 1)
                                      for item in line.lstrip("# ").split())
                elif line.strip():
                    yield line

        data = np.loadtxt(rows(), ndmin=2)

    nt, seed, stride, total = (int(meta[key]) for key in
                                ("Nt", "seed", "save_every", "total_updates"))
    eta = float(meta["eta"])
    if nt < 2 or stride < 1 or total < stride or not np.isclose(eta, beta / nt):
        raise ValueError("Parametri incompatibili")
    n = total // stride
    if (footer.get("completed") != "1" or int(footer.get("measurements", -1)) != n
            or data.shape != (n, 4) or not np.isfinite(data).all()
            or data[0, 0] != stride or not np.all(np.diff(data[:, 0]) == stride)):
        raise ValueError("Simulazione incompleta o misure non valide")
    return nt, seed, eta, stride, data


def equilibrium(nt, eta):
    """Valori esatti sul reticolo finito, dalla matrice quadratica dell'azione."""
    q = 4 * np.sin(np.pi * np.arange(nt) / nt)**2
    eigenvalues = eta + q / eta
    y2 = np.mean(1 / eigenvalues)
    kinetic = y2 / 2
    return (0.0, y2, kinetic, y2)


def plot_run(out, nt, seed, eta, stride, data, max_step, block_size):
    # Il tempo sull'asse x è il numero di cicli MC, non il tempo euclideo.
    if max_step:
        data = data[data[:, 0] <= max_step]
    if not len(data):
        raise ValueError("Nessuna misura nell'intervallo scelto")
    step, y, y2, k_naive = data.T
    kinetic = 1 / (2 * eta) - k_naive
    energy = kinetic + y2 / 2
    series = (y, y2, kinetic, energy)
    labels = (r"$\overline{y}$", r"$\overline{y^2}$", r"$K$", r"$H'$")
    refs = equilibrium(nt, eta)

    # La media a blocchi qui serve soltanto a visualizzare il transiente,
    # non a stimare l'errore statistico.
    nblocks = len(step) // block_size
    stop = nblocks * block_size
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    for ax, values, label, ref in zip(axes.flat, series, labels, refs):
        ax.plot(step, values, ".", ms=2, alpha=.25, color="#2877B8")
        if nblocks:
            centers = step[:stop].reshape(nblocks, block_size).mean(axis=1)
            means = values[:stop].reshape(nblocks, block_size).mean(axis=1)
            ax.plot(centers, means, lw=2, color="#2877B8", label="Block mean")
        ax.axhline(ref, color="#D14859", ls="--", lw=1.1, label="Exact lattice mean")
        ax.set_ylabel(label)
        ax.grid(False)
    for ax in axes[-1, :]:
        ax.set_xlabel("Monte Carlo cycles")
    axes[0, 0].legend(frameon=False, fontsize=12)
    fig.tight_layout()
    out.mkdir(parents=True, exist_ok=True)
    filename = out / f"thermalization_seed{seed}_step{max_step}_block{block_size}.png"
    fig.savefig(filename, dpi=300)
    plt.close(fig)
    print(f"Nt={nt}, seed={seed}, stride={stride}: {filename}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=("both", *BETA), default="both")
    parser.add_argument("--Nt", type=int, nargs="+")
    parser.add_argument("--seed", type=int, nargs="+")
    parser.add_argument("--max-step", type=int, default=2000,
                        help="Ultimo ciclo mostrato; 0 mostra tutti i dati")
    parser.add_argument("--block-size", type=int, default=20,
                        help="Numero di misure per media grafica")
    parser.add_argument("--data-dir", type=Path, default=BASE / "results-tau-exp")
    parser.add_argument("--out-dir", type=Path, default=BASE / "thermalization_analysis")
    args = parser.parse_args()
    if args.max_step < 0 or args.block_size < 1 or (args.Nt and min(args.Nt) < 2):
        parser.error("Parametri non validi")
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next(f for f in ("Palatino", "TeX Gyre Pagella", "DejaVu Serif") if f in fonts)
    plt.rcParams.update({"font.family": font, "mathtext.fontset": "stix",
                         "axes.labelsize": 21, "xtick.labelsize": 18,
                         "ytick.labelsize": 18})

    failed = False
    for study in BETA if args.study == "both" else (args.study,):
        count = 0
        for path in sorted((args.data_dir / study).glob("Nt*/*.txt")):
            try:
                # Filtri sul nome prima di leggere le serie.
                if args.Nt and int(path.parent.name.split("_")[0][2:]) not in args.Nt:
                    continue
                if args.seed and int(path.stem.rsplit("seed", 1)[1]) not in args.seed:
                    continue
                nt, seed, eta, stride, data = read_run(path, BETA[study])
                plot_run(args.out_dir / study / f"Nt{nt}", nt, seed, eta, stride,
                         data, args.max_step, args.block_size)
                count += 1
            except (OSError, ValueError, KeyError, IndexError) as exc:
                print(f"Escluso {path}: {exc}", flush=True)
                failed = True
        if not count:
            print(f"Nessuna serie valida per {study}", flush=True)
            failed = True
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
