# coding

**Stato:** implementato (sezione 3.1).

`cargo run -p fdt-lab-coding` calcola CRC, distanze dei codici a blocco, corregge un burst con Reed–Solomon, misura la BER di Viterbi hard e soft, dei codici a blocco con decisione hard e soft (massima verosimiglianza), e dei codici iterativi (LDPC con belief propagation, turbo con BCJR) vicino al limite di Shannon. Le simulazioni usano un seme fisso, quindi l'output è riproducibile.
Teoria ed esercizi: [`docs/content/corso/3-1.md`](../../docs/content/corso/3-1.md).
