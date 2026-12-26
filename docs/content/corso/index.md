# Come sono fatte le sezioni

Il programma ha sei parti e diciassette sezioni. A ogni sezione corrispondono una pagina, un crate Rust (o una sua
parte) e quasi sempre un laboratorio. La colonna **Verifica** dice come il codice viene controllato oltre che con i
valori numerici noti: di solito una simulazione indipendente, che deve dare lo stesso risultato della formula.

Quattro sigle compaiono già nei titoli: **WLAN** (*Wireless Local Area Network*, rete locale senza fili), **DCF**
(*Distributed Coordination Function*, il modo in cui le stazioni Wi-Fi si contendono il canale) e **ARQ**
(*Automatic Repeat reQuest*, la ritrasmissione automatica dei dati persi), insieme a **HDLC** (*High-level Data Link
Control*, un protocollo di collegamento). Tutte le altre sono spiegate nella pagina in cui compaiono, e raccolte nel
[glossario delle sigle](../reference/sigle.md).

| Sezione | Crate | Laboratorio | Verifica |
|---|---|---|---|
| [1.1 Generalità](1-1.md) | `fdt-arp` | `arp-spoof` | la cache di indirizzi avvelenata e le sue difese; l'attacco alla cache dei nomi a dominio, contro la formula $2^{16}/F$ |
| [1.2 Modi di trasferimento](1-2.md) | `fdt-switching` | `switching` | dimensione ottima del pacchetto, pila di etichette, blocco su più tratte, cifratura a strati verificata con i vettori ufficiali |
| [1.3 Accesso multiplo](1-3.md) | `fdt-mac` | `aloha` | il protocollo ALOHA con il metodo Monte Carlo, accesso con ascolto del canale simulato evento per evento, variante p-persistente, codici di Gold |
| [2.1 Ethernet di base](2-1.md) | `fdt-ethernet`, `fdt-mac` | `aloha`, `learning-switch` | codice di controllo a 32 bit, contesa simulata con l'effetto cattura, codifica di linea 4B/5B, intestazione del controllo di collegamento logico |
| [2.2 Ethernet commutata](2-2.md) | `fdt-ethernet` | `learning-switch` | reti virtuali, protezione delle porte, porta d'uscita contro la coda M/M/1/K, albero di copertura distribuito contro calcolato |
| [2.3 WLAN: radio e DCF](2-3.md) | `fdt-wlan` | `dcf` | modello di Bianchi contro tre simulazioni, terminale nascosto, scelta adattiva della velocità |
| [2.4 WLAN: architettura](2-4.md) | `fdt-wlan` | `wlan-path` | intestazioni salto per salto, frame di gestione, duplicati e riassemblaggio |
| [3.1 Codici](3-1.md) | `fdt-coding` | `coding` | distanze, decodifica algebrica contro tabella, decisione soft, codici iterativi |
| [3.2 ARQ e HDLC](3-2.md) | `fdt-arq` | `arq` | limiti delle finestre, timer, sessioni con rigetto e interrogazione, codifica di rete |
| [4.1 Propagazione](4-1.md) | `fdt-propagation` | `cell-planning` | copertura di Jakes, fading di Rayleigh e di Rice simulati, durata degli affievolimenti, diversità |
| [4.2 Riuso cellulare](4-2.md) | `fdt-cellular` | `cell-planning` | geometria esatta, griglia esagonale, approssimazione di Schwartz–Yeh, canali fissi contro Erlang B |
| [5.1 Segnali](5-1.md) | `fdt-signals` | `fourier` | rect ∗ rect = tri, rumore in cascata in cifre e in temperature, ricerca di un preambolo |
| [5.2 Fourier](5-2.md) | `fdt-signals` | `fourier` | Parseval, trasformata veloce uguale alla diretta, rumore di quantizzazione, effetto apertura, compressione logaritmica |
| [5.3 Trasmissione](5-3.md) | `fdt-modulation` | `ber-awgn` | errori sul bit con il metodo Monte Carlo, catena con filtro adattato, spettri misurati, banda laterale unica |
| [6.1 Pura perdita](6-1.md) | `fdt-queueing` | `erlang` | catena di Markov, insensibilità, trabocco a due stadi, Erlang B per un numero non intero di circuiti |
| [6.2 Markov](6-2.md) | `fdt-markov` | `queue-sim` | transitorio, processo di Poisson, tempi di assorbimento, catena immersa |
| [6.3 Code](6-3.md) | `fdt-queueing` | `queue-sim` | legge di Little, M/M/1/K, Pollaczek–Khinchine, priorità e servizio a turno, reti di Jackson simulate |

## Struttura di una pagina

1. **Che cosa serve sapere**: le sezioni da leggere prima e che cosa saprai fare alla fine. Le basi (decibel,
   probabilità, sinusoidi, numeri complessi) sono in [Prima di cominciare](prima-di-cominciare.md).
2. **La teoria**: il problema, un esempio con i numeri, poi definizioni e formule, ricavate quando la dimostrazione è
   breve. Le parti segnate *Approfondimento* si possono saltare alla prima lettura.
3. **Nel codice**: il frammento Rust che la implementa, preso dal repository.
4. **Diagrammi**: aspetti fisici (topologie, celle, propagazione) e trasmissivi (sequenze di messaggi, andamenti nel
   tempo, catene di stati), disegnati con D2.
5. **Prova tu**: nelle sezioni [1.3](1-3.md), [5.1](5-1.md), [5.2](5-2.md) e [6.3](6-3.md) alcuni riquadri fanno
   cambiare i valori e mostrano subito l'effetto.
6. **In breve**: le idee da ricordare. Se una non è chiara, conviene tornare indietro prima degli esercizi.
7. **Esercizi**: ogni esercizio è un riquadro con il testo; la soluzione, svolta per passi numerati, si apre con un
   clic. I numeri si ricontrollano con [`fdt-calc`](../reference/fdt-calc.md) o con il laboratorio.

!!! note "Convenzioni"
    Il testo è in italiano; i termini tecnici restano in inglese quando è l'uso comune (frame, throughput, backoff).
    I logaritmi sono in base 10 salvo avviso; i dB misurano i rapporti, i dBm le potenze riferite a 1 mW. $Q(x)$ è la
    coda della gaussiana standard. Le sigle sono sciolte alla prima occorrenza di ogni pagina.
