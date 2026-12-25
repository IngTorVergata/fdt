# arq

**Stato:** implementato (sezione 3.2).

`cargo run -p fdt-lab-arq` confronta Stop & Wait, Go-Back-N e Selective Repeat (formule e simulazione, anche con ACK persi, numeri di sequenza finiti e timer più lunghi del round trip), mette un frame HDLC sulla linea, fa girare sessioni con REJ, SREJ e polling, e misura il risparmio del network coding con perdite. Le simulazioni usano un seme fisso, quindi l'output è riproducibile.
Teoria ed esercizi: [`docs/content/corso/3-2.md`](../../docs/content/corso/3-2.md).
