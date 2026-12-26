# Prima di cominciare

Le telecomunicazioni usano molta matematica, ma quasi sempre la stessa: decibel, un po' di probabilità, seni e numeri
complessi. Questa pagina la riprende da zero, con i numeri prima delle formule. Se una parte ti è già familiare, prova
la domanda che la chiude e passa alla successiva.

## Numeri molto grandi e molto piccoli

Una fibra trasporta miliardi di bit al secondo; un ricevitore lavora con miliardesimi di milliwatt. Si usano le potenze
di dieci e i prefissi:

| Prefisso | Vale | Esempio |
|---|---|---|
| G (giga) | $10^9$ | 1 Gb/s: un miliardo di bit al secondo |
| M (mega) | $10^6$ | 20 MHz: la banda di un canale Wi-Fi |
| k (kilo) | $10^3$ | 64 kb/s: una telefonata digitale |
| m (milli) | $10^{-3}$ | 1 ms: un millesimo di secondo |
| µ (micro) | $10^{-6}$ | 51.2 µs |
| n (nano) | $10^{-9}$ | 1 ns: la luce percorre 30 cm |

Un tempo di trasmissione è una divisione: 1000 bit a 10 Mb/s durano $10^3 / 10^7 = 10^{-4}$ s, cioè 100 µs. Un tempo di
propagazione pure: in un cavo il segnale viaggia a circa $2 \times 10^8$ m/s, quindi 2 km richiedono 10 µs. Sono due
cose diverse, e il corso le confronterà di continuo.

## I decibel

Il **logaritmo** in base 10 di un numero è l'esponente a cui elevare 10 per ottenerlo: $\log_{10} 1000 = 3$. Trasforma i
prodotti in somme: $\log_{10}(ab) = \log_{10} a + \log_{10} b$.

Un rapporto fra due potenze si misura in **decibel** (dB):

$$
\text{rapporto in dB} = 10\log_{10}\frac{P_1}{P_2}
$$

Con quattro valori a memoria si fanno quasi tutti i conti:

| Rapporto | 1 | 2 | 10 | 100 | 1/2 | 1/10 |
|---|---|---|---|---|---|---|
| in dB | 0 | circa 3 | 10 | 20 | circa −3 | −10 |

Un fattore 40 è $2 \times 2 \times 10$, quindi circa $3 + 3 + 10 = 16$ dB. Se un cavo perde 3 dB e l'amplificatore che
lo segue ne guadagna 20, il totale è $+17$ dB: non serve moltiplicare nulla.

I decibel misurano **rapporti**. Per una potenza vera serve un riferimento: i **dBm** sono i decibel rispetto a 1 mW. 0
dBm è 1 mW, 20 dBm sono 100 mW, −90 dBm un miliardesimo di milliwatt.

```ask
? Un trasmettitore da 100 mW perde 80 dB lungo il percorso. Quanta potenza arriva?
- 20 mW
+ −60 dBm
- −80 dBm
100 mW sono 20 dBm, e in decibel si sottrae: $20 - 80 = -60$ dBm, cioè un milionesimo di milliwatt.
```

## Probabilità: contare i casi

La **probabilità** di un evento è la frazione di volte in cui accade, se si ripete l'esperimento molte volte. Va da 0 a
1.

Due eventi sono **indipendenti** se sapere l'esito di uno non dice nulla sull'altro. In quel caso le probabilità si
**moltiplicano**. Un canale sbaglia ogni bit con probabilità $p = 0.001$, indipendentemente dagli altri. Un frame di
1000 bit arriva intatto se sono giusti tutti:

$$
(1 - 0.001)^{1000} = 0.368
$$

Due frame su tre hanno almeno un errore, anche se il canale sbaglia un bit su mille. Il trucco usato qui serve sempre:
invece di «almeno uno», si calcola «nessuno» e si sottrae da 1.

### Media e varianza

La **media** $E[X]$ è il valore attorno a cui si assesta il risultato medio di molte prove: si pesano i valori con le
loro probabilità. Per un dado, $(1 + 2 + 3 + 4 + 5 + 6)/6 = 3.5$.

La **varianza** $\sigma^2$ è la media del quadrato della distanza dalla media, e dice quanto i risultati sono sparsi. La
sua radice $\sigma$, la **deviazione standard**, si misura nelle stesse unità del dato.

### Tre distribuzioni che torneranno sempre

**Poisson: quanti arrivi?** Mille persone, ognuna con una probabilità su mille di telefonare in questo minuto. In media
chiama una persona, ma quante chiamano davvero? Quando le sorgenti sono molte e ciascuna è rara, conta solo la media
$m$:

$$
P(k \text{ arrivi}) = \frac{m^k}{k!}\,e^{-m}
$$

In particolare la probabilità che non arrivi **nessuno** è $e^{-m}$, dove $e \approx 2.718$. Con $m = 1$ fa 0.368: lo
stesso numero del frame di prima, e non è un caso. Mille bit con un errore atteso sono la stessa situazione.

**Esponenziale: quanto si aspetta?** Se gli arrivi sono di Poisson, con $\lambda$ arrivi al secondo in media, l'attesa
fino al prossimo supera $t$ secondi con probabilità $e^{-\lambda t}$ e dura in media $1/\lambda$.

**Gaussiana: quanto disturba il rumore?** La somma di moltissimi piccoli contributi indipendenti ha la forma a campana.
Il rumore elettrico nasce proprio così, dal moto di miliardi di elettroni. Bastano media e $\sigma$; la domanda tipica è
quanto è probabile superare la media di almeno $x$ deviazioni standard, e la risposta si chiama $Q(x)$:

| $x$ | 0 | 1 | 2 | 3 | 4.26 |
|---|---|---|---|---|---|
| $Q(x)$ | 0.5 | 0.16 | 0.023 | 0.0013 | $10^{-5}$ |

$Q$ scende sempre più in fretta. È il motivo per cui, in un ricevitore, pochi dB in più fanno crollare gli errori.

```ask
? Un segnale vale $+1$ e il rumore ha $\sigma = 0.5$. Si sbaglia se il rumore porta il totale sotto zero. Con quale probabilità?
- 0.5
- 0.16
+ 0.023
Il rumore deve superare 1 in verso contrario, cioè $1/0.5 = 2$ deviazioni standard: $Q(2) = 0.023$.
```

## Le sinusoidi

Una sinusoide è l'oscillazione più semplice:

$$
x(t) = A\cos(2\pi f t + \varphi)
$$

- $A$ è l'**ampiezza**: quanto si allontana da zero;
- $f$ è la **frequenza**, in hertz (Hz): quante oscillazioni in un secondo. Una dura $T = 1/f$, il **periodo**;
- $\varphi$ è la **fase**: a che punto dell'oscillazione si trova in $t = 0$. Un giro completo sono $2\pi$ radianti.

La potenza di un segnale è proporzionale al quadrato dell'ampiezza. Per questo raddoppiare l'ampiezza quadruplica la
potenza, cioè la alza di 6 dB.

Due sinusoidi della stessa frequenza si possono rinforzare o cancellare: dipende dalla differenza di fase. In fase le
ampiezze si sommano; sfasate di mezzo giro si sottraggono. È quello che accade fra i cammini di un segnale radio.

## I numeri complessi, usati come frecce

Un numero complesso $a + jb$ è un punto del piano, cioè una freccia che parte dall'origine. $j$ è l'unità immaginaria,
con $j^2 = -1$ (gli ingegneri non usano $i$, che è la corrente). La freccia ha una lunghezza $|z| = \sqrt{a^2 + b^2}$ e
un angolo.

La **formula di Eulero** dà un nome alla freccia di lunghezza 1 e angolo $\theta$:

$$
e^{j\theta} = \cos\theta + j\sin\theta
$$

Moltiplicare due numeri complessi moltiplica le lunghezze e **somma gli angoli**. Ecco perché sono comodi: cambiare
fase, con i coseni, richiede formule di trigonometria; con le frecce è una rotazione.

$e^{j2\pi f t}$ è una freccia che gira $f$ volte al secondo. La sua ombra sull'asse orizzontale è il coseno. Due frecce
che girano in versi opposti danno una somma sempre reale:

$$
\cos(2\pi f t) = \frac{e^{j2\pi f t} + e^{-j2\pi f t}}{2}
$$

Da qui vengono le **frequenze negative**: non sono oscillazioni misteriose, ma frecce che girano nell'altro verso.

Una sinusoide di frequenza nota si può quindi descrivere con una sola freccia ferma, di lunghezza $A$ e angolo
$\varphi$: è il suo **fasore**. $z^*$, il **coniugato**, è la freccia con l'angolo cambiato di segno.

```ask
? Quanto vale $e^{j\pi}$?
- 1
+ −1
- $j$
$\pi$ è mezzo giro: la freccia punta a sinistra. Moltiplicare per $-1$ vuol dire proprio invertire la fase.
```

## Integrali: basta saperli leggere

In queste pagine $\int x(t)\,dt$ si può sempre leggere così: dividi il tempo in fettine larghe $\Delta t$, moltiplica il
valore di $x$ in ciascuna per $\Delta t$, somma tutto. È l'area sotto la curva, ed è esattamente ciò che fa il codice
del corso. Un simbolo $\sum$ è la stessa cosa quando i valori sono già separati.

## In breve

- In decibel i prodotti diventano somme: 3 dB è un raddoppio, 10 dB un fattore dieci. I dBm sono riferiti a 1 mW.
- Le probabilità di eventi indipendenti si moltiplicano; per «almeno uno» si calcola «nessuno».
- Con molte sorgenti rare, la probabilità di zero arrivi è $e^{-m}$. $Q(x)$ dice quanto spesso il rumore supera $x$
  deviazioni standard.
- Un numero complesso è una freccia: moltiplicare per $e^{j\theta}$ la fa ruotare di $\theta$.
- Un integrale è una somma di fettine.

Ora puoi iniziare dalla sezione [1.1](1-1.md).
