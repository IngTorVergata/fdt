# learning-switch

**Stato:** implementato (sezione 2.1, 2.2).

`cargo run -p fdt-lab-learning-switch` mostra un frame Ethernet byte per byte (anche con LLC/SNAP) e uno switch che impara, inoltra, filtra, inonda e dimentica; poi MAC flooding e port security, due switch con VLAN su un trunk, le perdite di una porta d'uscita contesa e lo Spanning Tree, calcolato e distribuito con i suoi tempi di convergenza. Le simulazioni usano un seme fisso, quindi l'output è riproducibile.
Teoria ed esercizi: [`docs/content/corso/2-2.md`](../../docs/content/corso/2-2.md).
