# wlan-path

**Stato:** implementato (sezione 2.4).

`cargo run -p fdt-lab-wlan-path` fa passare un pacchetto da STA1 a STA2 attraverso due access point collegati da un WDS e stampa, salto per salto, ToDS/FromDS e i ruoli dei quattro indirizzi. Poi l'ingresso in una BSS (beacon, probe, autenticazione, associazione), il roaming fra due AP con l'aggiornamento degli switch, la frammentazione con l'eliminazione dei duplicati e il suo costo su un canale rumoroso.
Teoria ed esercizi: [`docs/content/corso/2-4.md`](../../docs/content/corso/2-4.md).
