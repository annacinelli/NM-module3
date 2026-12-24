#!/usr/bin/env bash
# Gestione comune delle simulazioni indipendenti in parallelo.
set -euo pipefail
cd -- "$(dirname -- "$0")"

kind=${1:-}
shift
workers=${1:-}
if [[ ! $workers =~ ^[1-9][0-9]{0,5}$ ]]; then
    echo "Uso: $0 production|tau workers [thermodynamics|spectrum] [Nt ...]" >&2
    exit 1
fi
shift
study=thermodynamics
if [[ ${1:-} == thermodynamics || ${1:-} == spectrum ]]; then
    study=$1
    shift
fi

# Nuovi seed base per le serie preliminari: non sovrascrivono i dati precedenti.
case "$kind:$study" in
    production:thermodynamics)
        program=main; default_base=700000; default_T=500000000; default_stride=10
        mapfile -t defaults < <(seq 4 1 50) ;;
    production:spectrum)
        program=main_spectrum; default_base=10700000; default_T=500000000; default_stride=10
        defaults=(100 140 160 200) ;;
    tau:thermodynamics)
        program=tau_exp_main; default_base=20800000; default_T=1000000; default_stride=1
        defaults=(4 10 20 30 40 50) ;;
    tau:spectrum)
        program=tau_exp_main_spectrum; default_base=30800000; default_T=1000000; default_stride=1
        defaults=(60 80 100 200) ;;
    *) echo "Studio non valido" >&2; exit 1 ;;
esac

if (($#)); then
    Nt_values=("$@")
else
    Nt_values=("${defaults[@]}")
fi

# Una realizzazione per Nt (anche per lo studio preliminare).
# REPLICAS permette di eseguire piu realizzazioni indipendenti.
replicas=${REPLICAS:-1}
first_replica=${REPLICA_START:-1}
for value in "$replicas" "$first_replica"; do
    [[ $value =~ ^[1-9][0-9]{0,5}$ ]] || { echo "REPLICAS/REPLICA_START non validi" >&2; exit 1; }
done

T=${TOTAL_UPDATES:-$default_T}
Nth=${NTH:-auto}
stride_setting=${SAVE_EVERY:-$default_stride}
seed_base=${SEED_BASE:-$default_base}
lag=${MAX_LAG:-}
[[ $T =~ ^[1-9][0-9]*$ ]] || { echo "TOTAL_UPDATES non valido" >&2; exit 1; }
[[ $Nth == auto || $Nth =~ ^(0|[1-9][0-9]*)$ ]] || { echo "NTH non valido" >&2; exit 1; }
if [[ $stride_setting != auto && ! $stride_setting =~ ^[1-9][0-9]*$ ]]; then
    echo "SAVE_EVERY non valido" >&2; exit 1
fi
[[ $seed_base =~ ^(0|[1-9][0-9]{0,14})$ ]] || { echo "SEED_BASE non valido" >&2; exit 1; }
[[ -z $lag || $lag == auto || ( $kind == tau && $lag == none ) || $lag =~ ^(0|[1-9][0-9]*)$ ]] || { echo "MAX_LAG non valido" >&2; exit 1; }
if [[ $study == thermodynamics && -n $lag ]]; then
    echo "MAX_LAG valido solo per lo spettro" >&2; exit 1
fi

# Nt unici: non permetto che due processi scrivano lo stesso file.
declare -A seen=()
for Nt in "${Nt_values[@]}"; do
    if [[ ! $Nt =~ ^[1-9][0-9]{0,9}$ ]] || (( Nt < 2 || Nt > 2147483647 )); then
        echo "Nt non valido: $Nt" >&2; exit 1
    fi
    if [[ ${seen[$Nt]+yes} ]]; then
        echo "Nt duplicato: $Nt" >&2; exit 1
    fi
    seen[$Nt]=1
done

if [[ $study == spectrum && -z $lag ]]; then
    if [[ $kind == tau ]]; then lag=none; else lag=auto; fi
fi

make "$program"
mkdir -p "../results/logs/$program"
LOG_DIR=$(mktemp -d "../results/logs/$program/run_$(date +%Y%m%d_%H%M%S)_XXXXXX")
export LOG_DIR program T Nth lag
printf '# Nt T Nth save_every seed max_lag replica\n' > "$LOG_DIR/jobs.txt"
# Mantengo il seed della prima realizzazione; un intervallo di 2^31
# separa le altre, anche per Nt diversi nell'intervallo ammesso.
for ((r=first_replica; r<first_replica+replicas; r++)); do
    for Nt in "${Nt_values[@]}"; do
        seed=$((seed_base + Nt + (r-1)*2147483648))
        # Default: 1 ciclo nello studio preliminare, 10 in produzione.
        # SAVE_EVERY=auto ripristina gli intervalli precedenti.
        stride=$stride_setting
        if [[ $stride == auto ]]; then
            if [[ $kind == production ]]; then
                stride=10
            else
                if [[ $study == thermodynamics ]]; then beta=5; else beta=10; fi
                if (( Nt <= 2*beta )); then stride=1
                elif (( Nt <= 4*beta )); then stride=3
                elif (( Nt <= 6*beta )); then stride=5
                else stride=10
                fi
            fi
        fi
        printf '%s %s %s %s %s %s %s\n' "$Nt" "$T" "$Nth" "$stride" "$seed" "${lag:--}" "$r" >> "$LOG_DIR/jobs.txt"
    done
done
printf 'Programma: %s | processi: %s | Nt: %s | repliche per Nt: %s | casi: %s\nLog: %s\n' \
    "$program" "$workers" "${#Nt_values[@]}" "$replicas" "$(( ${#Nt_values[@]} * replicas ))" "$LOG_DIR"
if [[ $study == spectrum ]]; then
    if [[ $kind == tau && ( -z $lag || $lag == none ) ]]; then
        echo "Termalizzazione spettro: solo step, y, y2, K_naive (beta_hw=10)."
    else
        echo "Attenzione: ogni misura produce 2+4*(max_lag+1) colonne; controllare lo spazio su disco."
    fi
fi

# Una nuova simulazione parte non appena si libera un worker.
# stdout e stderr di ogni processo sono salvati in un log separato.
if cut -d ' ' -f1,4,5 "$LOG_DIR/jobs.txt" | tail -n +2 |
    xargs -r -n 3 -P "$workers" bash -c '
        Nt=$1; stride=$2; seed=$3
        log="$LOG_DIR/Nt${Nt}_seed${seed}.log"
        args=("$Nt" "$T" "$Nth" "$stride" "$seed")
        if [[ -n $lag ]]; then args+=("$lag"); fi
        if "./$program" "${args[@]}" > "$log" 2>&1; then
            rc=0
        else
            rc=$?
        fi
        printf "Nt=%s save_every=%s seed=%s exit=%s log=%s\n" "$Nt" "$stride" "$seed" "$rc" "$log"
        exit "$rc"
    ' _; then
    echo "Tutte le simulazioni completate."
else
    echo "Almeno una simulazione non completata; controllare i log." >&2
    exit 1
fi
