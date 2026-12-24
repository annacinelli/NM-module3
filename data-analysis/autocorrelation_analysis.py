#!/usr/bin/env python3
"""Autocorrelazioni Monte Carlo delle osservabili dell'oscillatore armonico."""
import argparse
from pathlib import Path

import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

BASE = Path(__file__).resolve().parent.parent / "results"
STUDIES = {
    "thermodynamics": (5, (4, 10, 20, 30, 40, 50), 20800000),
    "spectrum": (10, (60, 80, 100, 200), 31000000),
}
OBS = {"y": r"$C_{\overline{y}}(t)$", "y2": r"$C_{\overline{y^2}}(t)$",
       "K": r"$C_K(t)$", "H": r"$C_{H'}(t)$"}
SPECTRUM_OBS = {"y": r"$C_{\overline{y}}(t)$", "y2": r"$C_{\overline{y^2}}(t)$",
                "y3": r"$C_{\overline{y^3}}(t)$", "A": r"$C_{\overline{A}}(t)$"}
CHUNK = 262144
READ_CHUNK = 65536
SEED_INTERVAL = 2147483648


def read_run(path, nt, beta, seed, sweeps, discard, study):
    """Leggo un file per volta, a blocchi; controllo header, step e footer."""
    spectrum = study == "spectrum"
    layout = "spectrum_moments_v1" if spectrum else "thermo_primary_v1"
    columns = ["step", "y", "y2", "y3" if spectrum else "K_naive"]
    with path.open() as f:
        meta = dict(item.split("=", 1) for item in f.readline().lstrip("# ").split())
        if (int(meta["Nt"]) != nt or float(meta["beta_hw"]) != beta
                or int(meta["seed"]) != seed or int(meta["total_updates"]) != sweeps
                or int(meta["Nth"]) != 0 or meta["update_unit"] != "cycle"
                or meta["data_layout"] != layout
                or not np.isclose(float(meta["eta"]), beta / nt)):
            raise ValueError("Metadati incompatibili")
        if f.readline().lstrip("# ").split() != columns:
            raise ValueError("Intestazioni delle colonne incompatibili")
        stride = int(meta["save_every"])
        if stride <= 0:
            raise ValueError("Intervallo di salvataggio non valido")
        count = sweeps // stride
        skip = discard // stride
        n = count - skip
        if n < 2:
            raise ValueError("Serie troppo corta dopo lo scarto")
        data = np.empty((len(columns)-1, n), dtype=np.float64)
        footer = {}

        def rows():
            for line in f:
                if line.startswith("#"):
                    if "completed=" in line:
                        footer.update(item.split("=", 1)
                                      for item in line.lstrip("# ").split())
                elif line.strip():
                    yield line

        seen = 0
        # Carico blocchi di righe, senza mantenere in RAM la colonna step.
        from itertools import islice
        stream = rows()
        while True:
            batch = list(islice(stream, READ_CHUNK))
            if not batch:
                break
            block = np.loadtxt(batch, ndmin=2)
            end = seen + len(block)
            if (block.shape[1] != len(columns) or end > count
                    or not np.isfinite(block).all()
                    or not np.array_equal(block[:, 0], np.arange(seen + 1, end + 1) * stride)):
                raise ValueError("Misure o step non validi")
            start = max(skip, seen)
            if start < end:
                data[:, start-skip:end-skip] = block[start-seen:, 1:].T
            seen = end
    if seen != count or footer.get("completed") != "1" or int(footer.get("measurements", -1)) != count:
        raise ValueError("Simulazione incompleta")
    return stride, data


def autocorrelation(x, max_lag):
    """Covarianza a lag non negativo, centrata sulla media della serie.
    FFT a blocchi di origini + sovrapposizione: ciascuna coppia contata una
    volta, incluse quelle tra blocchi; memoria FFT limitata.
    """
    n = len(x)
    if not 0 <= max_lag < n or n <= 2 * max_lag:
        raise ValueError("Serie troppo corta rispetto al lag massimo")
    mu = x.mean()
    covsum = np.zeros(max_lag + 1)
    block_size = max(CHUNK, max_lag)
    for start in range(0, n, block_size):
        end = min(start + block_size, n)
        a = x[start:end] - mu
        b = x[start:min(end + max_lag, n)] - mu
        # Padding sufficiente a impedire wrap-around per i lag richiesti.
        size = next_fast_len(len(a) + max_lag, real=True)
        cross = rfft(a, n=size)
        np.conjugate(cross, out=cross)
        cross *= rfft(b, n=size)
        covsum += irfft(cross, n=size)[:max_lag + 1]
    cov = covsum / (n - np.arange(max_lag + 1))
    if not np.isfinite(cov).all() or cov[0] <= 0:
        raise ValueError("Varianza nulla o non valida")
    return cov / cov[0]


def run_acfs(data, study, max_lag):
    if study == "spectrum":
        y, y2, y3 = data
        # A e' la combinazione lineare dei momenti della stessa configurazione.
        A = y3 - 1.5*y
        return {key: autocorrelation(x, max_lag)
                for key, x in (("y", y), ("y2", y2), ("y3", y3), ("A", A))}
    y, y2, naive = data
    # C_K = C_K_naive: il segno e la costante non cambiano la ACF.
    # Per H posso omettere la costante 1/(2 eta), che si cancella centrando.
    result = {key: autocorrelation(x, max_lag)
              for key, x in (("y", y), ("y2", y2), ("K", naive))}
    energy = 0.5 * y2 - naive
    result["H"] = autocorrelation(energy, max_lag)
    return result


def setup_plot():
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next(f for f in ("Palatino", "TeX Gyre Pagella", "DejaVu Serif") if f in fonts)
    plt.rcParams.update({"font.family": font, "mathtext.fontset": "stix",
                         "axes.labelsize": 21, "xtick.labelsize": 18,
                         "ytick.labelsize": 18, "legend.fontsize": 16})


def process(study, args):
    labels = SPECTRUM_OBS if study == "spectrum" else OBS
    keys = list(labels)
    beta, defaults, base = STUDIES[study]
    base = args.seed_base if args.seed_base is not None else base
    sizes = args.Nt or defaults
    out = args.out_dir / study / (f"sweeps{args.sweeps}_discard{args.discard}"
                                f"_lag{args.max_lag}_seed{base}_R{args.replicas}")
    out.mkdir(parents=True, exist_ok=True)
    results, errors = {}, []
    for nt in sorted(set(sizes)):
        runs, strides, seeds = [], [], []
        for r in range(args.replicas):
            seed = base + nt + r * SEED_INTERVAL
            name = f"Nt{nt}_beta_hw{beta}"
            path = args.data_dir / study / name / f"{name}_seed{seed}.txt"
            try:
                stride, data = read_run(path, nt, beta, seed, args.sweeps, args.discard, study)
                try:
                    lag = args.max_lag // stride
                    if lag < 1:
                        raise ValueError("Lag massimo minore dell'intervallo di salvataggio")
                    if strides and stride != strides[0]:
                        raise ValueError("Intervalli diversi fra repliche: non medio")
                    acfs = run_acfs(data, study, lag)
                finally:
                    del data
                runs.append(acfs)
                strides.append(stride)
                seeds.append(seed)
                print(f"{study}: Nt={nt}, seed={seed}, stride={stride}: OK", flush=True)
            except (OSError, ValueError, KeyError) as exc:
                msg = f"{path}: {exc}"
                errors.append(msg)
                print(msg, flush=True)
        # Non medio un insieme parziale senza avvisare.
        if len(runs) != args.replicas:
            print(f"Nt={nt}: escluse le curve (repliche valide {len(runs)}/{args.replicas})", flush=True)
            continue
        t = np.arange(len(runs[0][keys[0]])) * strides[0]
        result = {}
        for key in keys:
            a = np.asarray([x[key] for x in runs])
            avg = a.mean(axis=0)
            sem = a.std(axis=0, ddof=1) / np.sqrt(len(a)) if len(a)>1 else np.full_like(avg, np.nan)
            result[key] = (avg, sem)
        results[nt] = (t, result)
        cols = [t, *[c for key in keys for c in result[key]]]
        np.savetxt(out / f"acf_Nt{nt}.txt", np.column_stack(cols), fmt="%.10g",
                   header=f"Nt={nt} beta_hw={beta} stride={strides[0]} seeds={','.join(map(str,seeds))}\n"
                          + "lag_cycles " + " ".join(f"C_{k} SEM_{k}" for k in keys))
    (out / "missing.txt").write_text("\n".join(errors))
    if not results:
        return False

    colors = plt.get_cmap("viridis")(np.linspace(.08, .85, len(results)))
    def draw(ax, key, label):
        for (nt, (t, result)), color in zip(sorted(results.items()), colors):
            avg, sem = result[key]
            ax.plot(t, avg, lw=2, marker="o", ms=2.8, color=color, label=rf"$N_t={nt}$")
            if args.replicas > 1:
                ax.fill_between(t, avg-sem, avg+sem, color=color, alpha=.18, linewidth=0)
        ax.axhline(0, color="gray", lw=.8)
        ax.set(xlabel=r"Monte Carlo lag $t$ (cycles)", ylabel=label,
               xlim=(0, args.max_lag))
        ax.grid(False)

    for key, label in labels.items():
        fig, ax = plt.subplots(figsize=(8, 5.5))
        draw(ax, key, label)
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(out / f"acf_{key}.png", dpi=300)
        plt.close(fig)
    print(f"Grafici e ACF: {out}", flush=True)
    return not errors


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", choices=("both", *STUDIES), default="both")
    p.add_argument("--Nt", type=int, nargs="+")
    p.add_argument("--sweeps", type=int, default=1000000)
    p.add_argument("--replicas", type=int, default=1)
    p.add_argument("--seed-base", type=int)
    p.add_argument("--discard", type=int, default=0, help="Cicli iniziali scartati, non misure")
    p.add_argument("--max-lag", type=int, default=200, help="Lag massimo in cicli Monte Carlo")
    p.add_argument("--data-dir", type=Path, default=BASE / "results-tau-exp")
    p.add_argument("--out-dir", type=Path, default=BASE / "autocorrelation_analysis")
    args = p.parse_args()
    if (args.sweeps <= 0 or args.replicas <= 0 or args.discard < 0
            or args.discard >= args.sweeps or args.max_lag <= 0
            or (args.Nt and min(args.Nt)<2) or (args.seed_base is not None and args.seed_base<0)):
        p.error("Parametri non validi")
    if args.study == "both" and (args.Nt or args.seed_base is not None):
        p.error("Con --Nt o --seed-base specificare un solo --study")
    setup_plot()
    good = [process(s, args) for s in (STUDIES if args.study == "both" else (args.study,))]
    return int(not all(good))


if __name__ == "__main__":
    raise SystemExit(main())
