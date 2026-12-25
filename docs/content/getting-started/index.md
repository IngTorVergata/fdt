# Da dove partire

Bastano **Rust** (versione stabile, con `rustfmt` e `clippy`) e **git**. Il progetto usa soltanto la libreria standard
di Rust: non c'è nessuna dipendenza da scaricare.

=== "macOS"

    ```sh
    xcode-select --install                                         # linker e git
    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh # Rust
    ```

=== "Debian / Ubuntu"

    ```sh
    sudo apt install build-essential git curl python3
    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
    ```

Apri un nuovo terminale e scarica il progetto:

```sh
git clone https://github.com/IngTorVergata/fdt.git
cd fdt
make check     # formattazione, clippy, tutti i test, controllo della struttura
make labs      # tutti i laboratori, nell'ordine del programma
```

Il file `rust-toolchain.toml` sceglie la versione stabile di Rust e, al primo comando `cargo`, installa da solo
`rustfmt` e `clippy`. Python serve soltanto a `make check`, per lo script che controlla la struttura del repository.

## I comandi

| Comando | Cosa fa |
|---|---|
| `cargo test -p fdt-queueing` | esegue i test di un solo crate (un crate è una libreria o un programma Rust) |
| `cargo run -p fdt-lab-dcf` | esegue un laboratorio (i nomi sono nella tabella delle [sezioni](../corso/index.md)) |
| `cargo run -q -p fdt-calc -- help` | elenca i comandi della [calcolatrice](../reference/fdt-calc.md) |
| `cargo doc --workspace --open` | apre nel browser la documentazione del codice, generata da `rustdoc` |

!!! tip "Simulazioni lente?"
    Alcuni laboratori ripetono una simulazione centinaia di migliaia di volte (metodo Monte Carlo): l'accesso al
    canale con ALOHA, la DCF (*Distributed Coordination Function*) del Wi-Fi, la BER (*Bit Error Rate*, probabilità
    di errore sul bit), le code. `make labs` li compila già ottimizzati; per lanciarne uno a mano nello stesso modo
    aggiungi `--release`, per esempio `cargo run --release -p fdt-lab-ber-awgn`.
