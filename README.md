# HarmonicOscillator

Oscillatore armonico quantistico, formulazione path-integral su reticolo temporale
periodico. Contiene i moduli C, i test, i quattro programmi di generazione e gli
script Bash. È inclusa l'analisi preliminare della termalizzazione in Python.

## Compilazione

Su Linux, con GCC, Make e GNU xargs:

```bash
cd data-generation
make
make test
```

## Quattro programmi

| Programma | beta*hbar*omega | Unità di step | T originale | Nth originale (default provvisorio) | Salvataggio |
|---|---:|---|---:|---:|---:|
| main | 5 | ciclo completo | 500000000 | 40000/Nt | 10 |
| main_spectrum | 10 | ciclo completo | 500000000 | 40000/Nt | 10 |
| tau_exp_main | 5 | ciclo completo | 10000000 | 0 | 1 |
| tau_exp_main_spectrum | 10 | ciclo completo | 10000000 | 0 | 1 |

Un ciclo completo (lattice_sweep) comprende una sweep heat-bath e cinque
sweep microcanoniche, cioè 6*Nt aggiornamenti locali. T include Nth.
Le misure sono salvate ai passi Nth+stride, Nth+2*stride, ... (numerazione da 1).
La scelta originale 40000/Nt NON è una stima verificata della termalizzazione.
Le serie tau_exp con Nth=0 contengono il transiente iniziale. Per stimare
l'autocorrelazione all'equilibrio andrà scartata la termalizzazione. Tutte le
misure sono effettuate alla stessa fase del ciclo.
Le distanze temporali euclidee (lag dei correlatori) sono distinte dal tempo MC.

## Esecuzione di un caso singolo

```bash
./main 40 10000 1000 10 700040
./main_spectrum 100 10000 1000 10 10700100 25
./tau_exp_main 40 100000 0 1 20700040
./tau_exp_main_spectrum 100 100000 0 1 30700100
```

Gli argomenti sono Nt, T, Nth (oppure auto), save_every, seed ed
eventualmente max_lag (solo spettro, incluso). T, Nth e save_every sono in
cicli completi. Nello spettro di produzione il lag massimo di default è
max(0, floor(Nt/4)-1), come Bonati; nel preliminare sono salvate solo le
osservabili primarie (max_lag=none). Con max_lag=auto si attivano i correlatori
anche in questo preliminare, oppure si indica esplicitamente il lag massimo.
I seed identificano sequenze riproducibili e stream PCG separati.

## Piccole prove in parallelo

```bash
TOTAL_UPDATES=10000 NTH=1000 bash run_main_parallel.sh 4 thermodynamics 20 40
TOTAL_UPDATES=10000 NTH=1000 bash run_main_parallel.sh 4 spectrum 100 140
TOTAL_UPDATES=100000 NTH=0 bash run_tau_exp_main_parallel.sh 4 thermodynamics 20 40
TOTAL_UPDATES=100000 NTH=0 bash run_tau_exp_main_parallel.sh 4 spectrum 100 140
```

Gli script accettano workers, studio e lista opzionale di Nt.
Senza lista, la termodinamica conserva le griglie degli script originali:
produzione Nt=4,5,...,50; studio preliminare Nt=4,10,20,30,40,50.
Per lo spettro preliminare, default Nt=60,80,100,200 (Bonati);
la griglia di produzione resta per ora Nt=100,140,160,200 (dalla relazione).
Variabili opzionali: TOTAL_UPDATES, NTH, SAVE_EVERY, SEED_BASE, MAX_LAG (spettro),
REPLICAS (default 5 per i preliminari, 1 per la produzione), REPLICA_START
(default 1; indice della prima replica da generare).
Attenzione: senza TOTAL_UPDATES, solo i programmi di produzione avviano
le simulazioni lunghe originali; i preliminari usano 10000000 cicli.
Lo spettro di produzione salva una riga per misura con 2+4*(max_lag+1) colonne, e con i
default originali può richiedere oltre 100 GB per caso: partire con un test e scegliere la durata
e la frequenza definitiva solo dopo una verifica.

## Primo passo: termalizzazione

Da data-generation, lanciare i due studi separatamente:

```bash
bash run_tau_exp_main_parallel.sh 4 thermodynamics
bash run_tau_exp_main_parallel.sh 4 spectrum
```

Ogni Nt viene simulato con cinque realizzazioni indipendenti.
Ciascuna parte a freddo (y_i=0), con 10000000 cicli e una misura per ciclo,
senza alcuno scarto. Le due temperature sono beta_hw=5 e beta_hw=10;
per entrambe si salvano step, y, y2, K_naive (circa 0.53 GB per caso
in formato testo per realizzazione, circa 26,5 GB complessivi). Per più realizzazioni
rilanciare con SEED_BASE diverso; i file precedenti non vengono sovrascritti.
Per una prova più corta: `TOTAL_UPDATES=1000000 bash run_tau_exp_main_parallel.sh 4 thermodynamics`.
Se la prima realizzazione è già stata completata con gli stessi parametri,
si possono lanciare soltanto le altre quattro con `REPLICA_START=2 REPLICAS=4`
prima del comando Bash corrispondente. Non concatenare le serie di seed diversi.
Se esistono output del vecchio studio in aggiornamenti locali, usare un nuovo
seed per non confonderli con le nuove serie.

Da data-analysis (richiede numpy e matplotlib):

```bash
python3 thermalization_analysis.py --study thermodynamics
python3 thermalization_analysis.py --study spectrum
```

Per esempio, per visualizzare solo Nt=200 e i primi 500 cicli:
`python3 thermalization_analysis.py --study spectrum --Nt 200 --max-step 500 --block-size 10`.
I PNG sono salvati in results/thermalization_analysis/<studio>/Nt.../.
I pannelli confrontano le misure e le medie per blocchi grafici con i valori
esatti a reticolo finito. I blocchi qui non rappresentano una stima degli errori.
Non viene scelto automaticamente Nth: confrontare più seed e successivamente
analizzare le autocorrelazioni dopo lo scarto del transiente, prima di fissare
la termalizzazione definitiva per la produzione.

## Output

- results/results-thermodynamics/Nt.../
- results/results-spectrum/Nt.../
- results/results-tau-exp/thermodynamics/Nt.../
- results/results-tau-exp/spectrum/Nt.../
- results/logs/<programma>/run_.../: jobs.txt e un log per caso.

I file sono identificati da Nt, beta_hw e seed, e non vengono sovrascritti.
Per ripetere una prova, scegliere un altro seed o gestire esplicitamente il
file precedente. Il footer completed=1 indica che il ciclo è terminato;
verificare anche la riuscita della chiusura tramite exit code e log.
I file di produzione e i binari sono esclusi da Git.

Termodinamica (data_layout=thermo_primary_v1): quattro colonne
step, y, y2, K_naive (termine positivo originale). L'energia cinetica,
totale e viriale si costruiscono a posteriori in data-analysis:
K=1/(2*eta)-K_naive; H=K+y2/2; H_virial=y2.

Spettro (data_layout=wide_correlators_v1): una riga per configurazione,
step, y2, G_y_0, G_y2_0, G_y3_0, G_A_0, G_y_1, ... fino a max_lag incluso.
I quattro correlatori NON connessi, per y, y^2, y^3, A=y^3-1.5*y,
sono raggruppati per lag crescente. Nell'analisi sottrarre <y^2>^2
per il correlatore connesso di y^2; per gli operatori dispari si può
usare la simmetria di parità. Costruire masse efficaci ed errori con
blocked jackknife. Non interpretabile come il vecchio formato a 7 colonne.
Si mantengono le 12 cifre decimali dei file originali.
Il campionamento rimane deterministico (1 heat-bath + 5 microcanoniche);
il formato dei dati si ispira al ModuleB di Bonati, non la scelta casuale
dell'aggiornamento della sua versione attuale.
Fonte: https://github.com/claudio-bonati/NumericalMethods/tree/master/ModuleB

## Moduli

- geometry: reticolo 1D, cold start, vicini periodici precalcolati.
- random, pcg32min: PCG32, uniformi e gaussiane standard tramite Box-Muller
  polare; vengono utilizzati entrambi i numeri prodotti.
- paths: aggiornamenti heat-bath e microcanonici, azione, osservabili e correlatori.
- utils: creazione cartelle, conversione di argomenti numerici, nomi dei file e
  apertura esclusiva/chiusura controllata degli output.
- run_common: argomenti, ciclo comune, salvataggi, log.

Con beta_hw = beta*hbar*omega, si imposta eta = beta_hw/Nt.
L'azione restituita da euclidean_action è S_E/hbar. Le energie sono in unità
hbar*omega; y è adimensionale. L'estimatore cinetico comprende il termine
1/(2*eta). L'estimatore viriale dell'energia è y^2 mediato sul reticolo.
