# ber-awgn

**Stato:** implementato (sezione 5.3).

`cargo run -p fdt-lab-ber-awgn` confronta BER teorica e simulata di BPSK, QPSK, 16-QAM e 64-QAM su canale AWGN, segue una catena in banda base campione per campione (radice di coseno rialzato, filtro adattato, diagramma a occhio), misura gli spettri con il metodo di Welch e mostra la SSB. Con `-- --svg <cartella>` ridisegna i diagrammi a occhio. Le simulazioni usano un seme fisso, quindi l'output è riproducibile.
Teoria ed esercizi: [`docs/content/corso/5-3.md`](../../docs/content/corso/5-3.md).
