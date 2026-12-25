# switching

**Stato:** implementato (sezione 1.2).

`cargo run -p fdt-lab-switching` confronta i ritardi di commutazione di circuito, di messaggio e di pacchetto, cerca la dimensione ottima del pacchetto, misura la multiplazione statistica, segue un percorso a label e una pila MPLS, simula il blocco di un circuito su più tratte e manda una cella Tor attraverso tre strati di ChaCha20-Poly1305. Le simulazioni usano un seme fisso, quindi l'output è riproducibile.
Teoria ed esercizi: [`docs/content/corso/1-2.md`](../../docs/content/corso/1-2.md).
