# fdt-calc: la calcolatrice

`fdt-calc` porta le formule del corso nel terminale, per ricontrollare i risultati degli esercizi. Ogni comando
riceve dei numeri e stampa il risultato; se gli argomenti sono troppi, troppo pochi o non numerici, il programma
segnala l'errore e mostra l'uso corretto. Un elenco di parametri che termina con `...` accetta quanti valori si
vuole: `encap` riceve la dimensione dei dati utili (*payload*) e poi quelle di tutte le intestazioni (*header*).

L'elenco dei comandi è l'aiuto del programma, in inglese. Le sigle che vi compaiono sono sciolte nelle sezioni
indicate negli esempi e raccolte nel [glossario delle sigle](sigle.md).

```sh
cargo run -q -p fdt-calc -- erlang-b 10 17
# oppure, una volta compilato:
cargo build --release -p fdt-calc
./target/release/fdt-calc cluster 18 4
```

```text
usage: fdt-calc <command> <numbers...>

  erlang-b    A N                 blocking of N circuits offered A Erlang
  circuits    A B                 circuits for blocking <= B
  traffic     N B                 Erlang that N circuits carry at blocking B
  erlang-c    A C                 probability of waiting in M/M/C
  engset      K C beta            K sources, C servers, beta Erl per idle source
  mm1         lambda mu           M/M/1 indices
  mmc         lambda mu c         M/M/C indices
  mm1k        lambda mu K         M/M/1 with K places: loss and delay
  mg1         lambda E[S] E[S2]   M/G/1 mean wait (Pollaczek-Khinchine)
  overflow    A N n2              overflow of A from N circuits on n2 more
  shannon     B_hz SNR_dB         AWGN capacity
  ebn0min     eta                 Shannon limit on Eb/N0 at R/B = eta
  cost231     f_MHz hb hm d_km    COST-231 Hata (medium city, metropolitan)
  sirout      N gamma sigma_dB SIR_dB SIR outage with shadowing (omni, 120, 60)
  tcp         MSS_bytes RTT_s loss TCP throughput with random losses
  encap       payload header...   encapsulation efficiency, any number of headers (bytes)
  noise       T_K B_hz            thermal noise kTB
  aloha       G                   pure and slotted ALOHA throughput
  csma        G a                 non-persistent CSMA throughput
  arq         p a W               S&W, GBN and SR efficiency
  fer         ber bits            frame error probability
  bdp         rate_bps rtt_s      bandwidth-delay product
  dcf         n rts(0/1)          802.11 saturation (Bianchi, FHSS)
  fspl        d_m f_hz            free-space path loss
  hata        f_MHz hb hm d_km    Okumura-Hata (medium, large city, suburban, open)
  hata-range  f_MHz hb hm Lmax    distance of max loss, medium city
  margin      outage sigma_dB     lognormal fade margin
  outage      margin_dB sigma_dB  lognormal outage
  jakes       margin_dB sigma n   fraction of the cell area covered
  reuse       N gamma             D/R and SIR (omni, 120, 60 degrees)
  cluster     SIR_dB gamma        smallest cluster (omni, 120, 60 degrees)
  ber         EbN0_dB             BER: on-off, BPSK/QPSK, 8-PSK, 16-QAM, 64-QAM, FSK
  q           x                   Gaussian tail Q(x)
  qinv        p                   x such that Q(x) = p
  erfc        x                   complementary error function
  db          x                   linear -> dB
  lin         x_dB                dB -> linear
```

## Esempi, sezione per sezione

| Sezione | Domanda | Comando | Risposta |
|---|---|---|---|
| [1.1](../corso/1-1.md) | efficienza dell'incapsulamento TCP/IP su Ethernet con 1460 byte di dati | `encap 1460 20 20 14 4 8 12` | 0.9493, 78 byte di overhead |
| [1.3](../corso/1-3.md) | throughput di ALOHA a $G = 0.5$ | `aloha 0.5` | ALOHA puro 0.1839, ALOHA a intervalli (*slotted*) 0.3033 |
| [2.3](../corso/2-3.md) | 802.11 con 10 stazioni, accesso base | `dcf 10 0` | $\tau$ 0.0373, $p$ 0.2898, $S$ 0.7579 |
| [3.2](../corso/3-2.md) | ARQ con $p = 0.1$, $a = 10$, $W = 7$ | `arq 0.1 10 7` | S&W 0.043, GBN 0.188, SR 0.300 |
| [4.1](../corso/4-1.md) | margine per una probabilità di fuori servizio (*outage*) del 5%, $\sigma = 6$ dB | `margin 0.05 6` | 9.869 dB |
| [4.2](../corso/4-2.md) | cluster per 18 dB con $\gamma = 4$ | `cluster 18 4` | 7 / 4 / 3 |
| [5.3](../corso/5-3.md) | BER a 8 dB | `ber 8` | BPSK $1.9 \cdot 10^{-4}$ |
| [6.1](../corso/6-1.md) | circuiti per 10 Erl al 2% | `circuits 10 0.02` | 17 |
| [6.3](../corso/6-3.md) | M/M/1 con $\lambda = 8$, $\mu = 10$ | `mm1 8 10` | $L = 4$, $W = 0.5$ |
| [6.3](../corso/6-3.md) | memoria di 14 posti con $\rho = 0.8$ | `mm1k 0.8 1 14` | perdita 0.9% |
| [6.3](../corso/6-3.md) | M/D/1 a $\rho = 0.8$ | `mg1 0.8 1 1` | $W_q = 2$ |
| [6.1](../corso/6-1.md) | trabocco di 10 Erl da 10 circuiti verso 4 circuiti di riserva | `overflow 10 10 4` | 0.266 |
| [4.2](../corso/4-2.md) | probabilità che il SIR scenda sotto soglia, con $\sigma = 8$ dB | `sirout 7 4 8 18` | 0.62 / 0.35 / 0.23 |
| [5.3](../corso/5-3.md) | capacità di 1 MHz a 30 dB | `shannon 1e6 30` | 9.97 Mb/s |
| [3.2](../corso/3-2.md) | TCP con l'1% di perdite e un RTT di 100 ms | `tcp 1460 0.1 0.01` | 1.43 Mb/s |

!!! warning "Controlla sempre le unità"
    I comandi usano le unità scritte nel nome degli argomenti: `d_m` in metri, `d_km` in chilometri, `f_MHz` in
    megahertz, `f_hz` in hertz, `_dB` in decibel. Il modello di Hata vale soltanto nel suo intervallo di validità
    (150–1500 MHz, 1–20 km).
