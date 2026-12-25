# Architettura del codice

Il progetto è un **workspace Cargo**, cioè un insieme di librerie Rust (i *crate*) compilate insieme: una per ogni
area del programma, tutte basate soltanto sulla libreria standard, senza dipendenze esterne. Le dipendenze scendono
dall'alto verso il basso: i programmi usano i crate, i crate usano `fdt-math`, mai il contrario. Fra i crate ci sono
otto dipendenze, ciascuna per riusare un risultato di un'altra sezione:

- `fdt-arq` e `fdt-ethernet` usano i codici a ridondanza ciclica (CRC, *Cyclic Redundancy Check*) di `fdt-coding`;
- `fdt-wlan` e `fdt-arp` usano gli indirizzi di controllo dell'accesso al mezzo (MAC, *Medium Access Control*) di
  `fdt-ethernet`;
- `fdt-modulation` usa il segnale analitico di `fdt-signals`;
- `fdt-wlan` usa le probabilità di errore sul bit (BER, *Bit Error Rate*) di `fdt-modulation` per adattare la
  velocità di trasmissione;
- `fdt-mac` risolve il CSMA p-persistente (*Carrier Sense Multiple Access*) con le catene di `fdt-markov`;
- `fdt-cellular` usa lo shadowing correlato di `fdt-propagation` per il passaggio di cella (*handover*).

```d2
grid-rows: 3
grid-columns: 1
vertical-gap: 10
prog: "Programmi" {
  grid-rows: 1
  grid-columns: 2
  labs: "labs/: 13 laboratori"
  calc: "tools/fdt-calc"
}
mid: "Crate per area (tra parentesi le sezioni)" {
  grid-rows: 4
  grid-columns: 4
  grid-gap: 4
  arp: "fdt-arp\n(1.1)"
  switching: "fdt-switching\n(1.2)"
  mac: "fdt-mac\n(1.3, 2.1)"
  ethernet: "fdt-ethernet\n(2.1, 2.2)"
  wlan: "fdt-wlan\n(2.3, 2.4)"
  coding: "fdt-coding\n(3.1)"
  arq: "fdt-arq\n(3.2)"
  prop: "fdt-propagation\n(4.1)"
  cell: "fdt-cellular\n(4.2)"
  signals: "fdt-signals\n(5.1, 5.2)"
  modulation: "fdt-modulation\n(5.3)"
  markov: "fdt-markov\n(6.2)"
  queueing: "fdt-queueing\n(6.1, 6.3)"
}
math: "fdt-math: erfc · Q · dB · Complex · Rng"
math.class: accent
prog.class: group
mid.class: group
```

Le sigle della tabella sono sciolte nelle sezioni indicate e raccolte nel [glossario delle sigle](sigle.md).

| Cartella | Contenuto |
|---|---|
| `crates/core/math` | funzioni numeriche condivise: `erfc` accurata anche nelle code, $Q$ e $Q^{-1}$, dB, binomiale e Poisson, `Complex`, `Rng` deterministico |
| `crates/networks/` | `arp` (cache, avvelenamento della cache, ispezione dinamica, DNS), `switching` (TDM, ritardi, MPLS, blocco su più tratte, Tor con ChaCha20-Poly1305), `mac` (CDMA con Walsh e Gold, ALOHA, CSMA a eventi e p-persistente, CSMA/CD) |
| `crates/lan/` | `ethernet` (frame, LLC/SNAP, VLAN, 4B/5B, switch con port security, code delle porte, STP centralizzato e distribuito, TCAM), `wlan` (DCF, Bianchi, terminale nascosto, A-MPDU, adattamento della velocità, intestazioni, frame di gestione, frammentazione) |
| `crates/link/` | `coding` (CRC, lineari con decisione soft, ciclici, BCH, RS, interleaving, Viterbi, LDPC, turbo), `arq` (S&W/GBN/SR, simulatori, HDLC con SREJ e interrogazione, codifica di rete) |
| `crates/radio/` | `propagation` (Friis, due raggi, Hata, COST-231, shadowing, Rayleigh, Rice, fade, diversità, Jakes), `cellular` (cluster, griglia, SIR, Fenton–Wilkinson e Schwartz–Yeh, DCA, handover) |
| `crates/signals/` | `signals` (convoluzione, sincronizzazione, DFT/FFT, Welch, campionamento, sample and hold, leggi A/μ, rumore e temperatura), `modulation` (BER, QAM/PSK, ISI, filtro adattato e occhio, AM/SSB/FM, Shannon) |
| `crates/traffic/` | `markov` (catene a tempo continuo e a tempo discreto, catena immersa, assorbimento), `queueing` (Erlang B e C, anche con un numero non intero di circuiti, ora di punta, trabocco, Engset, M/M/1/K, M/G/1, priorità, processor sharing, Jackson, simulatori) |
| `labs/` | un programma per ogni esperimento, con risultati riproducibili |
| `tools/fdt-calc` | la [calcolatrice](fdt-calc.md) |
| `docs/` | questo sito |

## Principi

- **Ogni formula ha un test**, con valori di riferimento ottenuti in modo indipendente (tabelle, valori di controllo
  standard, esempi classici).
- **Dove possibile, una simulazione** indipendente conferma la formula: ALOHA, DCF, ARQ, BER, Erlang B, M/M/1, M/M/C,
  catene di Markov. Quando le due divergono, la differenza insegna qualcosa (la finestra della ripetizione selettiva,
  la geometria dei settori) ed è documentata.
- **Simulazioni deterministiche**: `fdt_math::Rng` (SplitMix64) con un seme fisso dà lo stesso risultato su ogni
  macchina.
- **Codice incluso, non copiato**: le pagine includono i frammenti compresi fra `// --8<-- [start:nome]` e
  `[end:nome]`, e `scripts/check_structure.py` verifica che esistano.
- **Prima la chiarezza, poi la velocità**: la DFT diretta accanto alla FFT, la tabella delle sindromi accanto al
  decodificatore algebrico dei codici BCH, così si possono confrontare l'algoritmo semplice e quello efficiente.

## Verifica

```sh
make check   # cargo fmt, clippy -D warnings, cargo test, scripts/check_structure.py
```

L'integrazione continua di GitHub (`.github/workflows/rust.yml`) esegue gli stessi controlli su Linux e macOS a ogni
modifica; `pages.yml` pubblica il sito su GitHub Pages.
