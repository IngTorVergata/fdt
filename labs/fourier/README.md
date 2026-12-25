# fourier

**Stato:** implementato (sezione 5.1, 5.2).

`cargo run -p fdt-lab-fourier` verifica rect ↔ sinc, la serie di un'onda quadra, la convoluzione, l'aliasing e la ricostruzione con le sinc; calcola cifra e temperatura di rumore, cerca un preambolo con la correlazione, misura l'effetto del sample and hold e l'SQNR con le leggi A e μ. Le simulazioni usano un seme fisso, quindi l'output è riproducibile.
Teoria ed esercizi: [`docs/content/corso/5-2.md`](../../docs/content/corso/5-2.md).
