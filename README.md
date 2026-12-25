# fdt — Fondamenti di Telecomunicazioni → Rust

Un **workspace Cargo didattico** che segue, sezione per sezione, il
[programma di Fondamenti di Telecomunicazioni](https://didattica.uniroma2.it/it/programma/index/insegnamento/219994-Fondamenti-Di-Telecomunicazioni)
dell'Università di Roma Tor Vergata (prof. Giuseppe Bianchi). Ogni sezione ha note originali con formule e diagrammi,
codice Rust testato, una simulazione che verifica la teoria, un laboratorio eseguibile ed esercizi svolti.

> **Progetto di studio indipendente**, non affiliato all'università né al docente. Le note non sostituiscono il
> materiale del corso. Il workspace usa solo la standard library, senza dipendenze esterne.

## Da dove partire

**Sito della documentazione:** <https://ingtorvergata.github.io/fdt/>, pubblicato da GitHub Actions a ogni push
su `main` (sorgenti in [`docs/`](docs/)).

**Repository:** <https://github.com/IngTorVergata/fdt>

- [`TODO.md`](TODO.md): checklist delle 17 sezioni del programma.
- [`ROADMAP.md`](ROADMAP.md): milestone e criteri di completamento.
- [`docs/content/corso/index.md`](docs/content/corso/index.md): matrice sezioni ↔ crate ↔ laboratori.
- [`docs/content/reference/architecture.md`](docs/content/reference/architecture.md): architettura.
- [`docs/content/reference/fdt-calc.md`](docs/content/reference/fdt-calc.md): la calcolatrice per gli esercizi.

## Il programma, in codice

| Parte | Argomenti | Crate |
|---|---|---|
| 1 · Introduzione | architetture, ARP e DNS poisoning, TDM, circuito/pacchetto, MPLS, Tor con ChaCha20-Poly1305, FDMA/TDMA, CDMA con codici di Gold, ALOHA, CSMA (anche p-persistente) | `fdt-arp`, `fdt-switching`, `fdt-mac` |
| 2 · Reti locali | Ethernet, LLC/SNAP, CSMA/CD ed effetto cattura, 4B/5B, switch con VLAN e port security, code delle porte, Spanning Tree distribuito, TCAM, 802.11 DCF, modello di Bianchi, terminale nascosto, A-MPDU, rate adaptation, associazione, roaming, frammentazione | `fdt-ethernet`, `fdt-wlan` |
| 3 · Controllo d'errore | CRC, codici lineari con decisione soft, Hamming, BCH, Golay, Reed–Solomon, interleaving, Viterbi, LDPC, turbo, S&W/GBN/SR, HDLC con REJ/SREJ e polling, network coding | `fdt-coding`, `fdt-arq` |
| 4 · Reti cellulari | Friis, due raggi, Hata, COST-231, shadowing, fading di Rayleigh e Rice, durata dei fade, diversità, Jakes, griglia esagonale, SIR con shadowing (Fenton–Wilkinson, Schwartz–Yeh), DCA, handover | `fdt-propagation`, `fdt-cellular` |
| 5 · Segnali e trasmissione | convoluzione, sincronizzazione, cifra e temperatura di rumore, Fourier, FFT, campionamento, sample and hold, leggi A/μ, ISI, filtro adattato e diagramma a occhio, spettri, BER, PSK/QAM/FSK, AM/SSB/FM, Shannon | `fdt-signals`, `fdt-modulation` |
| 6 · Traffico e code | Erlang B/C (anche per N reale), ora di punta, trabocco ed equivalente casuale, Engset, catene di Markov e catena immersa, M/M/1(/K), M/M/C, M/G/1, priorità, processor sharing, reti di Jackson, Little | `fdt-queueing`, `fdt-markov` |

## Requisiti

Rust stable con Rustfmt e Clippy (`rust-toolchain.toml` li seleziona), edition 2021, MSRV dichiarata 1.78. Per
studiare basta questo: il sito è già pubblicato. Node.js serve soltanto a chi modifica il sito e vuole vederlo in
locale prima del push (vedi [`docs/README.md`](docs/README.md)).

## Comandi

```bash
make check                                   # fmt, clippy, tutti i test, struttura
make labs                                    # tutti i laboratori in ordine di programma
cargo run -p fdt-lab-dcf                     # un laboratorio: 802.11, modello di Bianchi contro simulazione
cargo run -q -p fdt-calc -- erlang-b 10 17   # la calcolatrice
cargo run -q -p fdt-calc -- help
make docs                                    # solo per chi modifica il sito: anteprima locale (Node.js)
```

Laboratori: `arp-spoof`, `switching`, `aloha`, `learning-switch`, `dcf`, `wlan-path`, `coding`, `arq`, `cell-planning`,
`fourier`, `ber-awgn`, `erlang`, `queue-sim` (pacchetti `fdt-lab-<nome>`).

## Licenza

Codice e note originali con licenza MIT OR Apache-2.0 (vedi `LICENSE-MIT` e `LICENSE-APACHE`). Non copiare testo,
figure o esercizi dei libri o delle slide del corso: il programma fa solo da indice degli argomenti.
