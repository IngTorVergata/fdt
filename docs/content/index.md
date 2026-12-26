# fdt

**Fondamenti di Telecomunicazioni, ricostruito in Rust una formula alla volta.** Il repository segue il
[programma del corso](https://didattica.uniroma2.it/it/programma/index/insegnamento/219994-Fondamenti-Di-Telecomunicazioni)
di Ingegneria Elettronica a Tor Vergata (prof. Giuseppe Bianchi, 9 CFU, crediti formativi universitari). A ogni sezione
del programma corrisponde una pagina: spiega l'idea, mostra il codice Rust che la calcola o la simula, i test che la
verificano e un laboratorio da eseguire.

!!! warning "Progetto di studio indipendente"
    Non è materiale ufficiale del corso e non ha legami con l'università né con il docente. Le note sono scritte da
    zero; i testi di riferimento restano quelli indicati nel programma (Pattavina, le dispense di Bianchi e di Valdoni,
    le slide del docente). Nel dubbio, vale sempre il materiale del corso.

## Come funziona

```d2
direction: down
capire: "1 · Capire\nla sezione del programma\nformule · diagrammi · esempi"
calcolare: "2 · Calcolare\nil crate Rust che la implementa\ncodice vero, testato"
verificare: "3 · Verificare\nsimulazione contro teoria\nlaboratorio eseguibile"
capire -> calcolare -> verificare
verificare -> capire: sezione successiva { style.stroke-dash: 3 }
capire.class: accent
```

1. **Capire.** Ogni [pagina di sezione](corso/index.md) parte dal problema, ricava le formule e le applica a esempi
   numerici.
2. **Calcolare.** La stessa pagina mostra il codice Rust che implementa le formule, preso direttamente dal repository:
   non può mai essere superato.
3. **Verificare.** Quasi ogni formula è confermata da una simulazione indipendente, e un laboratorio ne stampa il
   confronto: l'accesso casuale ALOHA, il Wi-Fi, le ritrasmissioni, la probabilità di errore sul bit, i sistemi di
   Erlang, le code.

## Da dove cominciare

<div class="grid cards" markdown>

- **Devi preparare l'esame?** La [calcolatrice `fdt-calc`](reference/fdt-calc.md) risolve dal terminale gli esercizi
  tipici: blocco di Erlang, cluster cellulari, margini contro il fading, efficienza delle ritrasmissioni, probabilità
  di errore sul bit.
- **Cerchi la teoria?** Comincia da [Prima di cominciare](corso/prima-di-cominciare.md), poi la
  [sezione 1.1](corso/1-1.md), o sfoglia l'[indice del corso](corso/index.md).
- **Vuoi eseguire qualcosa?** [Installa Rust](getting-started/index.md) e lancia `make labs`.
- **Ti interessa il codice?** Leggi com'è organizzata l'[architettura](reference/architecture.md).

</div>
