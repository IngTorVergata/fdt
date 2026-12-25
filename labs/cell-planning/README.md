# cell-planning

**Stato:** implementato (sezione 4.1, 4.2, 6.1).

`cargo run -p fdt-lab-cell-planning` dimensiona un sistema cellulare: link budget, raggio di Hata, margine di shadowing, cluster dal SIR, traffico per cella. Misura anche fading di Rayleigh e di Rice, frequenza e durata dei fade, diversità, l'outage del SIR (Fenton–Wilkinson, Schwartz–Yeh, Monte Carlo), l'assegnazione dinamica dei canali e l'handover con isteresi. Con `-- --svg <cartella>` disegna le griglie esagonali di riuso. Le simulazioni usano un seme fisso, quindi l'output è riproducibile.
Teoria ed esercizi: [`docs/content/corso/4-2.md`](../../docs/content/corso/4-2.md).
