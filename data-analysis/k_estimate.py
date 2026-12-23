# per ogni quantità si calcola il k di saturazione, da utilizzare per il calcolo degli errori successivi

import numpy as np, os
from utils import find_file_paths_interactive, read_data_file_thermodinamics, read_data_file_correlators, extract_eta_from_foldername, extract_Nt_from_foldername
from plots import plot_estimated_error_vs_k


k_range = list(range(4, 51))


def update_saturation_files(saturazioni_globali, output_path):

    mappa_saturazioni = {}

    if os.path.exists(output_path):

        with open(output_path, "r") as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    try:
                        file_id, obs, k_str = line.strip().split(None, 2)
                        k_val = None if k_str == "NA" else int(k_str)
                        mappa_saturazioni[(file_id, obs)] = k_val
                    except Exception:
                        continue

    for file_id, obs, k in saturazioni_globali:
        mappa_saturazioni[(file_id, obs)] = k

    with open(output_path, "w") as f:
        f.write(f"# file_id                      osservabile     {os.path.basename(output_path).replace('.txt','')}\n")
        for (file_id, obs), k in sorted(mappa_saturazioni.items()):
            f.write(f"{file_id:<30} {obs:<14} {k if k is not None else 'NA'}\n")

    print(f"\n>> Risultati aggiornati in: {output_path}")

#------------------------------------------------------------

def estimate_k_thermodinamics():

    # si sceglie il file o i files che si vogliono utilizzare
    results_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../data-generation/results/thermodinamics"))
    file_paths = find_file_paths_interactive(results_dir)

    saturazioni_globali = []

    # per ognuno si estraggono le colonne e si calcola il k di saturazione, plottando per conferma
    for path in file_paths:

        m_y, m_y2, K_naive = read_data_file_thermodinamics(path)

        file_id = os.path.basename(path).replace(".txt", "")
        eta = extract_eta_from_foldername(file_id) # serve per il calcolo dell'energia interna

        k_sat = plot_estimated_error_vs_k(m_y, k_min = k_range[0], k_max = k_range[-1], func = lambda x: x)
        saturazioni_globali.append((file_id, "<y>", k_sat))

        k_sat = plot_estimated_error_vs_k(m_y2, k_min = k_range[0], k_max = k_range[-1], func = lambda x: x)
        saturazioni_globali.append((file_id, "<y^2>", k_sat))

        k_sat = plot_estimated_error_vs_k(K_naive, k_min = k_range[0], k_max = k_range[-1], func = lambda x: x)
        saturazioni_globali.append((file_id, "K_naive", k_sat))

        # per il <H> si usa jackknife
        k_sat = plot_estimated_error_vs_k((m_y2, K_naive), k_min = k_range[0], k_max = k_range[-1],
                                          secondary = True,
                                          primary_functions = [lambda y2: y2, lambda k: k],
                                          secondary_function = lambda y2, k: 0.5 * y2 - k + 0.5 / eta)
        saturazioni_globali.append((file_id, "H", k_sat))

    update_saturation_files(saturazioni_globali, os.path.join(os.path.dirname(__file__), "k_saturation_thermodinamics.txt"))



def estimate_k_correlators():

    results_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "../data-generation/results/correlators"))
    file_paths = find_file_paths_interactive(results_dir)

    saturazioni_globali = []

    for path in file_paths:

        m_y2, corr_0, corr_1, corr_2, corr_3 = read_data_file_correlators(path)

        file_id = os.path.basename(path).replace(".txt", "")
        Nt = extract_Nt_from_foldername(file_id)
        corr_data = [corr_0, corr_1, corr_2, corr_3]

        k_sat = plot_estimated_error_vs_k(m_y2, k_min = k_range[0], k_max = k_range[-1], func = lambda x: x)
        saturazioni_globali.append((file_id, "<y^2>", k_sat))

        for corr_type, data_array in enumerate(corr_data):
            N_deltat = Nt/4

            for t in range(N_deltat):
                corr_t = data_array[:, t]

                k_sat = plot_estimated_error_vs_k(corr_t, k_min = k_range[0], k_max = k_range[-1], func = lambda x: x)
                name = f"corr{corr_type}_t{t}"
                saturazioni_globali.append((file_id, name, k_sat))

    update_saturation_files(saturazioni_globali, os.path.join(os.path.dirname(__file__), "k_saturation_correlators.txt"))

