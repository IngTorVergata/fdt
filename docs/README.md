# docs: il sito di fdt

Un sito statico, tutto in TypeScript (anche gli script di build), con Vite e senza framework. Ogni pagina Markdown di
[`content/`](content/) diventa in fase di build un file HTML completo, con formule, diagrammi e codice già pronti: si
legge anche senza JavaScript, e così la leggono i motori di ricerca e gli assistenti AI.

- `index.html` (`src/landing.css`): la presentazione con le sei parti del corso.
- `src/render.ts`: dal Markdown all'HTML (riquadri, schede, formule KaTeX, codice evidenziato, inclusioni `--8<--`).
  I diagrammi li disegna `diagrams.ts` mentre i file vengono caricati.
- `src/site.ts`: compone ogni pagina nel modello `docs.html` (indice laterale da `content/SUMMARY.md`, titolo,
  descrizione, URL canonico, Open Graph, dati strutturati JSON-LD) e genera `sitemap.xml`, `docs/search.json`,
  `llms.txt` e `llms-full.txt` (l'indice e il testo completo per gli assistenti AI, secondo <https://llmstxt.org>).
- `prerender.ts`: dopo `vite build` scrive le pagine in `dist/docs/<percorso>/index.html` e la pagina `404.html`.
  In sviluppo le stesse pagine le serve il plugin `pages()` di `vite.config.ts`.
- `src/docs.ts` (`src/docs.css`): il poco JavaScript delle pagine: menu su telefono, ricerca, schede, pulsanti
  "Copia", domande, evidenziazione dell'indice della pagina.

Gli indirizzi seguono i file: `content/corso/1-1.md` è `docs/corso/1-1/`, `content/corso/index.md` è `docs/corso/`.

```sh
npm install
npm run dev       # sito di sviluppo, http://localhost:5173
npm run build     # controllo dei tipi (tsc), poi sito statico in dist/ (pagine, sitemap, llms.txt)
node check-math.ts   # dopo la build: formule in modo stretto e Markdown rimasto come testo
node check-models.ts # i modelli dei riquadri «Prova tu» contro fdt-calc (o `make models`)
rm -rf node_modules/.cache/fdt-diagrams   # ridisegna tutti i diagrammi da capo (di solito non serve)
```

Dalla radice del repository, `make docs` e `make site` fanno lo stesso. `.github/workflows/pages.yml` pubblica
`docs/dist` su GitHub Pages, all'indirizzo <https://ingtorvergata.github.io/fdt/>, a ogni push su `main`; per le
pull request controlla soltanto che il sito si costruisca. Una volta sola, un amministratore dell'organizzazione deve
scegliere **Settings → Pages → Source: GitHub Actions**. Il sito usa URL relativi (`base: './'` in `vite.config.ts`),
quindi funziona sotto `/fdt/` senza configurazione.

## Scrivere le pagine

- Ogni file `content/**/*.md` è una pagina; i file il cui nome inizia con `_` sono bozze.
- `content/SUMMARY.md` è l'indice laterale. I link fra pagine sono link `.md` relativi.
- Italiano per la prosa; codice, commenti e output dei programmi in inglese.
- Oltre al Markdown: formule `$…$` e `$$…$$`; riquadri `!!! note "Titolo"` e, richiudibili, `??? tip "Titolo"`, con il
  corpo rientrato di 4 spazi **e il marcatore a inizio riga** (dentro un altro riquadro va bene, dentro una voce di
  elenco no); schede `=== "macOS"`; blocchi ` ```packet ` per i formati dei frame (`0-15 Campo`, `*` finale per
  evidenziare, prima riga `bits 16` per righe da 16 bit).
- Domande: un blocco ` ```ask ` con `? domanda`, le risposte una per riga (`- sbagliata`, `+ giusta`) e poi la
  spiegazione, nascosta finché non si risponde.
- Riquadri «Prova tu»: un blocco ` ```explore nome ` con un titolo e una frase; i comandi sono in `src/explore.ts`, i
  modelli in `src/models.ts`.
- Ogni sezione inizia con il riquadro «Che cosa serve sapere» e si chiude, prima degli esercizi, con «In breve». Le
  parti da rimandare iniziano con «Approfondimento».
- Gli esercizi sono riquadri `!!! question "Esercizio N · Titolo"` con dentro la soluzione `??? success "Soluzione"`,
  svolta per passi numerati.
- Blocchi ` ```d2 ` ([D2](https://d2lang.com)), con le classi `X.class: accent | soft | muted | blank | group`. Tre
  regole tengono i diagrammi leggibili:
    1. **grafi** (nodi e archi): contenitori ammessi solo **senza griglia**; `direction: right` fino a 4–5 nodi in
       fila, altrimenti `direction: down`, perché i diagrammi troppo larghi scorrono;
    2. **griglie** (frame, timeline, pile, tabelle disegnate): **nessun arco**; `grid-rows` va scritto **prima** di
       `grid-columns`, così le celle si riempiono per righe; le celle vuote hanno `class: blank`;
    3. **scambi di messaggi**: `shape: sequence_diagram`, con eventuali gruppi.
  `link`, `label`, `style`, `shape` sono parole chiave di D2, non usarle come id.
- Una riga `--8<-- "crates/x/src/lib.rs:nome"` dentro un blocco di codice inserisce le righe fra
  `// --8<-- [start:nome]` e `// --8<-- [end:nome]` del file vero: il codice mostrato non invecchia.
  `scripts/check_structure.py` controlla che ogni inclusione esista.
