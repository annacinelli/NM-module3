import os, re, numpy as np
from blocking import blocking_with_k_blocks
from jackknife import jackknife_secondary_estimate
from utils import generate_unique_filename, get_highest_version_file, read_data_file_thermodinamics, k_load

BASE_DIR = os.path.dirname(__file__)
RESULTS_DIR = os.path.abspath(os.path.join(BASE_DIR, "../data-generation/results/thermodinamics"))
OUTPUT_DIR = os.path.abspath(os.path.join(BASE_DIR, "../data-analysis/analyzed_results/thermodinamics"))
K_SAT_FILE = os.path.join(BASE_DIR, "k_saturation_thermodinamics.txt")

folder_pattern = re.compile(r"Nt(\d+)_eta([0-9.]+)")



def main():

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    k_map = k_load(K_SAT_FILE)

    # dizionario: (Nt, eta) -> dict con i risultati
    results = {}

    # per ogni cartella in quella dei risultati, prende l'ultima versione dei files all'interno
    for folder in os.listdir(RESULTS_DIR):

        full_folder = os.path.join(RESULTS_DIR, folder)
        if not os.path.isdir(full_folder):
            continue
        match = folder_pattern.match(folder)
        if not match:
            continue

        Nt = int(match.group(1))
        eta = float(match.group(2))
        file_id = folder

        best_file = get_highest_version_file(full_folder)
        if not best_file:
            continue

        file_path = os.path.join(full_folder, best_file)
        print(f"Analizzo {file_path}")

        # prende i valori delle osservabili, estrae i k e calcola media e dev st
        y, y2, K = read_data_file_thermodinamics(file_path)

        # prepara dizionario locale
        results.setdefault((Nt, eta), {})

        # ⟨y⟩
        k = k_map.get((file_id, "<y>"))
        try:
            mean, err = blocking_with_k_blocks(y, k)
        except Exception:
            mean, err = np.nan, np.nan
        results[(Nt, eta)]["<y>"] = (mean, err)

        # ⟨y^2⟩
        k = k_map.get((file_id, "<y^2>"))
        try:
            mean, err = blocking_with_k_blocks(y2, k)
        except Exception:
            mean, err = np.nan, np.nan
        results[(Nt, eta)]["<y^2>"] = (mean, err)

        # K_naive
        k = k_map.get((file_id, "K_naive"))
        try:
            mean, err = blocking_with_k_blocks(K, k)
        except Exception:
            mean, err = np.nan, np.nan
        results[(Nt, eta)]["K_naive"] = (mean, err)

        # H
        k = k_map.get((file_id, "H"))
        try:
            mean, err = jackknife_secondary_estimate(
                (y2, K),
                primary_functions=[lambda y2: y2, lambda k: k],
                secondary_function=lambda y2, k: 0.5 * y2 - k + 0.5 / eta,
                k=k
            )
        except Exception:
            mean, err = np.nan, np.nan
        results[(Nt, eta)]["H"] = (mean, err)

    # output finale: # genera un file .txt dove salvare i risultati con gli errori
    output_file = generate_unique_filename(OUTPUT_DIR, prefix="thermodinamic_stats", suffix=".txt")

    with open(output_file, "w") as f:
        header = ["Nt", "eta",
                  "<y>", "err_y",
                  "<y^2>", "err_y2",
                  "K_naive", "err_K",
                  "H", "err_H"]
        f.write("# " + "\t".join(header) + "\n")

        for (Nt, eta), obs_dict in sorted(results.items()):
            row = [
                Nt, eta,
                obs_dict["<y>"][0], obs_dict["<y>"][1],
                obs_dict["<y^2>"][0], obs_dict["<y^2>"][1],
                obs_dict["K_naive"][0], obs_dict["K_naive"][1],
                obs_dict["H"][0], obs_dict["H"][1],
            ]
            formatted = "\t".join(f"{x:.8f}" if isinstance(x, float) else str(x) for x in row)
            f.write(formatted + "\n")

    print(f"\n>> Risultati salvati in: {output_file}")
