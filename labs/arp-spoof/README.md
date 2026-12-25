# arp-spoof

**Stato:** implementato (sezione 1.1).

`cargo run -p fdt-lab-arp-spoof` mostra la cache ARP di una vittima avvelenata da una risposta falsa, il frame che finisce all'attaccante e le due difese: voce statica e Dynamic ARP Inspection. Poi la stessa gara contro un resolver DNS (attacco di Kaminsky), con porta sorgente fissa e casuale.
Teoria ed esercizi: [`docs/content/corso/1-1.md`](../../docs/content/corso/1-1.md).
