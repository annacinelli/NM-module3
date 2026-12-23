import os, re, numpy as np
from collections import defaultdict


# -------------------


def extract_Nt_from_foldername(foldername):
    try:
        m = re.search(r'^Nt(\d+)_eta', foldername)

        return int(m.group(1)) if m else None
    except Exception:
        return None

def extract_eta_from_foldername(foldername):
    try:
        m = re.search(r'_eta([0-9.]+)$', foldername)

        return float(m.group(1)) if m else None
    except Exception:
        return None


def parse_selection_range(s, available):
    """
    Converte una stringa di selezione come '1 4 7 8-10'
    in una lista di interi filtrata su quelli disponibili.
    """
    selezionati = set()

    for part in s.split():
        if "-" in part:
            try:
                start, end = map(int, part.split("-"))
                selezionati.update(range(start, end + 1))
            except ValueError:
                pass
        else:
            try:
                selezionati.add(int(part))
            except ValueError:
                pass

    # mantiene solo quelli che esistono in available, nell’ordine di available
    return [v for v in available if v in selezionati]


def find_file_paths_interactive(data_dir):
    """
    Interfaccia interattiva per selezionare più file:
    - permette di scegliere uno o più Nt disponibili;
    - per ciascun  guida alla scelta della cartella e del file versione;
    - ritorna una lista di path completi dei file scelti e la lista di (Nt, eta).
    """
    version_pattern = re.compile(r"_v(\d+)\.txt$")

    # raggruppa le cartelle per Nt
    gruppi_per_Nt = defaultdict(list)

    for folder_name in os.listdir(data_dir):
        Nt = extract_Nt_from_foldername(folder_name)
        eta = extract_eta_from_foldername(folder_name)
        folder_path = os.path.join(data_dir, folder_name)

        if Nt is not None and eta is not None and os.path.isdir(folder_path):
            gruppi_per_Nt[Nt].append((folder_name, eta, folder_path))

    if not gruppi_per_Nt:
        raise RuntimeError(f"Nessuna cartella trovata in '{data_dir}' con formato Nt*_eta*")

    # mostra valori di Nt disponibili
    Nt_disponibili = sorted(gruppi_per_Nt.keys())
    print("\nValori di Nt disponibili:")
    for i, L in enumerate(Nt_disponibili):
        print(f"{i}: Nt = {Nt} ({len(gruppi_per_Nt[Nt])} cartelle)")

    # input multiplo: indici separati da spazio o "tutti"
    while True:
        scelta = input("\nSeleziona uno o più indici dei Nt desiderati (es. '0 2 3') oppure scrivi 'tutti': ").strip()
        if scelta.lower() == 'tutti':
            idx_scelti = list(range(len(Nt_disponibili)))
            break
        try:
            idx_scelti = list(map(int, scelta.split()))
            if all(0 <= idx < len(Nt_disponibili) for idx in idx_scelti):
                break
            else:
                print("Alcuni indici non validi. Riprova.")
        except ValueError:
            print("Input non valido. Riprova.")

    file_paths = []
    coppie_Nt_eta = []

    for idx_Nt in idx_scelti:
        Nt_scelto = Nt_disponibili[idx_Nt]
        cartelle_per_Nt = gruppi_per_Nt[Nt_scelto]

        # Se ci sono più cartelle per questo Nt, chiedo quale scegliere
        if len(cartelle_per_Nt) > 1:
            print(f"\nCartelle disponibili per Nt = {Nt_scelto}:")
            for i, (name, eta, _) in enumerate(cartelle_per_Nt):
                print(f"{i}: {name} (eta = {eta})")
            while True:
                try:
                    idx_cartella = int(input("Seleziona l’indice della cartella desiderata: "))
                    if 0 <= idx_cartella < len(cartelle_per_Nt):
                        break
                    else:
                        print("Indice non valido. Riprova.")
                except ValueError:
                    print("Input non valido. Inserisci un numero intero.")
        else:
            idx_cartella = 0

        folder_name, eta, folder_path = cartelle_per_Nt[idx_cartella]

        # Trova versioni disponibili
        files = [f for f in os.listdir(folder_path) if f.startswith(folder_name) and version_pattern.search(f)]
        versions = []
        for f in files:
            m = version_pattern.search(f)
            if m:
                versions.append((int(m.group(1)), f))
        versions.sort()

        if not versions:
            print(f"Nessun file versione trovato in '{folder_name}'. Skipping.")
            continue

        print(f"\nVersioni disponibili per {folder_name}:")
        for v, fname in versions:
            print(f"{v}  →  {fname}")

        available_versions = [v for v, _ in versions]

        while True:
            scelta_versioni = input(
                "Inserisci i numeri delle versioni desiderate (singoli o range, es. '1 4 7 8-10') oppure 'o' per tutte: "
            ).strip()
            if scelta_versioni.lower() == "o":
                versioni_scelte = available_versions
                break
            versioni_scelte = parse_selection_range(scelta_versioni, available_versions)
            if versioni_scelte:
                break
            else:
                print("Nessuna versione valida selezionata. Riprova.")

        for v in versioni_scelte:
            fname_scelto = f"{folder_name}_v{v}.txt"
            full_path = os.path.join(folder_path, fname_scelto)
            file_paths.append(full_path)
            coppie_Nt_eta.append((Nt_scelto, eta))

    return file_paths, coppie_Nt_eta


# -------------------


def update_tau_exp_file(Nt_values, tau_exp_values, results_path):
    """
    Crea o aggiorna un file .txt con due colonne: Nt   tau_exp.
    Se il file esiste, aggiorna solo gli Nt già presenti e aggiunge i nuovi.
    Se non esiste, lo crea da zero.
    """
    risultati = {}

    # Se esiste, leggi contenuto precedente
    if os.path.exists(results_path):
        with open(results_path, "r") as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    try:
                        Nt, tau = map(int, line.strip().split()[:2])
                        risultati[Nt] = tau
                    except ValueError:
                        continue

    # aggiungi o sovrascrivi con i nuovi valori
    for Nt, tau in zip(Nt_values, tau_exp_values):
        risultati[Nt] = tau

    with open(results_path, "w") as f:
        f.write("# Nt    tau_exp\n")
        for Nt in sorted(risultati):
            f.write(f"{Nt:<4} {risultati[Nt]}\n")


def read_tau_exp_file(filename):
    """
    Legge un file con due colonne: Nt    tau_exp
    Ignora righe che iniziano con #.
    """
    Nt_vals = []
    tau_exp_vals = []

    with open(filename, 'r') as f:
        for line in f:
            if line.strip().startswith('#') or not line.strip():
                continue  # Salta commenti o righe vuote
            parts = line.strip().split()
            if len(parts) >= 2:
                Nt_vals.append(int(parts[0]))
                tau_exp_vals.append(float(parts[1]))

    return Nt_vals, tau_exp_vals


def generate_unique_filename(base_dir, base_name="observables"):
    i = 1
    while True:
        candidate = os.path.join(base_dir, f"{base_name}_v{i}.txt")
        if not os.path.exists(candidate):
            return candidate
        i += 1


def read_data_file_thermodinamics(file_path):

    data = np.loadtxt(file_path)
    average_y_values = data[:, 1]
    average_y2_values = data[:, 2]
    K_naive = data[:, 3]

    return average_y_values, average_y2_values, K_naive

def read_data_file_correlators(file_path):

    data = np.loadtxt(file_path)
    deltat = data[:, 1]
    average_y2_values = data[:, 2]
    corr_0 = data[:, 3]
    corr_1 = data[:, 4]
    corr_2 = data[:, 5]
    corr_3 = data[:, 6]

    return deltat, average_y2_values, corr_0, corr_1, corr_2, corr_3



# -----------------------


def get_highest_version_file(folder):
    """
    Ritorna il file .txt con versione maggiore nella cartella.
    """
    txt_files = [f for f in os.listdir(folder) if f.endswith(".txt") and "_v" in f]
    if not txt_files:
        return None

    def parse_version(fn):
        try:
            return int(fn.split("_v")[-1].split(".")[0])
        except Exception:
            return -1
    best = max(txt_files, key=parse_version)

    return best


def read_analyzed_scalars(folder_path, prefix="scalars_stats"):
    """
    Legge il file con i dati scalari analizzati (⟨y⟩, ⟨y²⟩, K_naive, H, ...).

    Parametri:
        folder_path (str): path della cartella analyzed_results/
        prefix (str): prefisso del file da caricare (default: 'scalars_stats')

    Ritorna:
        List[List]: ogni riga contiene [Nt, eta, nome osservabile, media, errore]
    """
    # Trova il file con versione più alta
    files = sorted(f for f in os.listdir(folder_path) if f.startswith(prefix) and f.endswith(".txt"))
    if not files:
        raise FileNotFoundError(f"Nessun file '{prefix}*.txt' trovato in {folder_path}")
    
    path_file = os.path.join(folder_path, files[-1])
    data = []

    with open(path_file) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split()
            if len(parts) != 5:
                continue
            try:
                Nt = int(parts[0])
                eta = float(parts[1])
                observable = parts[2]
                mean = float(parts[3])
                err = float(parts[4])
                data.append([Nt, eta, observable, mean, err])
            except ValueError:
                continue

    return data


#------------------------------------------------------------

# ritorna una mappa in cui per ogni file analizzato, dà l'osservabile e il k corrispondente di saturazione
def k_load(path_txt):

    mappa = {}

    with open(path_txt) as f:
        lines = [line.strip() for line in f if line.strip() and not line.startswith("#")]

    for line in lines:
        parts = line.split()
        if len(parts) != 3:
            continue
        file_id, obs, k_str = parts
        k_val = None if k_str == "NA" else int(k_str)
        mappa[(file_id, obs)] = k_val

    return mappa


def read_data_file_correlators(file_path):
    """
    File righe: step, deltat, <y^2>, corr0, corr1, corr2, corr3
    Restituisce:
      m_y2: (N_samples,)
      corr_0..corr_3: (N_samples, N_deltat)
    """
    data = np.loadtxt(file_path)
    step   = data[:, 0].astype(int)
    deltat = data[:, 1].astype(int)
    y2     = data[:, 2]
    c0     = data[:, 3]
    c1     = data[:, 4]
    c2     = data[:, 5]
    c3     = data[:, 6]

    # ordina per (step, deltat)
    order = np.lexsort((deltat, step))
    step, deltat, y2, c0, c1, c2, c3 = step[order], deltat[order], y2[order], c0[order], c1[order], c2[order], c3[order]

    # lista dei Δt in ordine crescente
    deltats = np.unique(deltat)
    N_deltat = len(deltats)

    # per ogni Δt, mappa step -> indice per allineare
    # trova gli step comuni a tutti i Δt
    steps_per_dt = []
    maps_per_dt = []
    for dt in deltats:
        mask = (deltat == dt)
        s = step[mask]
        steps_per_dt.append(s)
        maps_per_dt.append({
            st: idx for idx, st in enumerate(s)
        })
    common_steps = set(steps_per_dt[0])
    for s in steps_per_dt[1:]:
        common_steps &= set(s)
    common_steps = np.array(sorted(common_steps))
    N_samples = len(common_steps)
    if N_samples == 0:
        raise ValueError("Nessuno step comune tra i diversi Δt. Controlla l'ordinamento/salvataggio.")

    # alloca matrici
    corr_0 = np.empty((N_samples, N_deltat))
    corr_1 = np.empty((N_samples, N_deltat))
    corr_2 = np.empty((N_samples, N_deltat))
    corr_3 = np.empty((N_samples, N_deltat))
    m_y2   = np.empty(N_samples)

    # riempi colonne per Δt
    for j, dt in enumerate(deltats):
        mask = (deltat == dt)
        s = step[mask]
        yy2 = y2[mask]
        cc0 = c0[mask]
        cc1 = c1[mask]
        cc2 = c2[mask]
        cc3 = c3[mask]
        dmap = {st: i for i, st in enumerate(s)}
        for i, st in enumerate(common_steps):
            idx = dmap[st]
            if j == 0:           # prendi y2 una volta sola (es. dalla colonna Δt=0)
                m_y2[i] = yy2[idx]
            corr_0[i, j] = cc0[idx]
            corr_1[i, j] = cc1[idx]
            corr_2[i, j] = cc2[idx]
            corr_3[i, j] = cc3[idx]

    return m_y2, corr_0, corr_1, corr_2, corr_3
