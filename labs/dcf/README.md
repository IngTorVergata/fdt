# dcf

**Stato:** implementato (sezione 2.3).

`cargo run -p fdt-lab-dcf` confronta il modello di Bianchi del DCF 802.11 con due simulazioni, misura l'overhead di 802.11b e 802.11a, l'anomalia di prestazione, il terminale nascosto con e senza RTS/CTS, l'aggregazione A-MPDU di 802.11n e la rate adaptation (ARF, Minstrel). Le simulazioni usano un seme fisso, quindi l'output è riproducibile.
Teoria ed esercizi: [`docs/content/corso/2-3.md`](../../docs/content/corso/2-3.md).
