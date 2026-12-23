import os, re, numpy as np
from blocking import blocking_with_k_blocks
from utils import generate_unique_filename, get_highest_version_file, read_data_file_correlators, k_load

BASE_DIR = os.path.dirname(__file__)
RESULTS_DIR = os.path.abspath(os.path.join(BASE_DIR, "../data-generation/results/correlators"))
OUTPUT_DIR = os.path.abspath(os.path.join(BASE_DIR, "../data-analysis/analyzed_results/correlators"))
K_SAT_FILE = os.path.join(BASE_DIR, "k_saturation_correlators.txt")

folder_pattern = re.compile(r"Nt(\d+)_eta([0-9.]+)")


import os, re, numpy as np
from blocking import blocking_with_k_blocks
from utils import generate_unique_filename, get_highest_version_file, k_load
# importa la nuova read_data_file_correlators definita sopra

BASE_DIR = os.path.dirname(__file__)
RESULTS_DIR = os.path.abspath(os.path.join(BASE_DIR, "../data-generation/results/correlators"))
OUTPUT_DIR = os.path.abspath(os.path.join(BASE_DIR, "../data-analysis/analyzed_results/correlators"))
K_SAT_FILE = os.path.join(BASE_DIR, "k_saturation_correlators.txt")

folder_pattern = re.compile(r"Nt(\d+)_eta([0-9.]+)")

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    k_map = k_load(K_SAT_FILE)
    rows = []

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

        m_y2, corr_0, corr_1, corr_2, corr_3 = read_data_file_correlators(file_path)
        corr_list = [corr_0, corr_1, corr_2, corr_3]

        # <y^2> (una stima unica, non dipende da deltat)
        k_y2 = k_map.get((file_id, "<y^2>"))
        try:
            y2_mean, y2_err = blocking_with_k_blocks(m_y2, k_y2)
        except Exception:
            y2_mean, y2_err = np.nan, np.nan

        # numero di Δt = numero di colonne
        N_deltat = corr_0.shape[1]

        # per ogni Δt, stima mean/err dei 4 correlatori
        for t in range(N_deltat):
            corr_means, corr_errs = [], []
            for j, corr_mat in enumerate(corr_list):
                series_t = corr_mat[:, t]
                k_corr = k_map.get((file_id, f"corr{j}_t{t}"))
                try:
                    m, e = blocking_with_k_blocks(series_t, k_corr)
                except Exception:
                    m, e = np.nan, np.nan
                corr_means.append(m)
                corr_errs.append(e)

            rows.append([
                Nt, eta, t,
                y2_mean, y2_err,
                corr_means[0], corr_errs[0],
                corr_means[1], corr_errs[1],
                corr_means[2], corr_errs[2],
                corr_means[3], corr_errs[3],
            ])

    # scrittura file
    output_file = generate_unique_filename(OUTPUT_DIR, prefix="correlator_stats", suffix=".txt")
    with open(output_file, "w") as f:
        header = [
            "Nt", "eta", "deltat",
            "<y^2>", "err_y2",
            "corr_0", "err_corr_0",
            "corr_1", "err_corr_1",
            "corr_2", "err_corr_2",
            "corr_3", "err_corr_3",
        ]
        f.write("# " + "\t".join(header) + "\n")
        for row in sorted(rows, key=lambda r: (r[0], r[1], r[2])):
            f.write("\t".join(f"{x:.8f}" if isinstance(x, float) else str(x) for x in row) + "\n")

    print(f"\n>> Risultati salvati in: {output_file}")
