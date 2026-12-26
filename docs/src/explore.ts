// The "Prova tu" boxes (```explore name): the reader changes a value and sees the answer at once. docs.ts loads this file
// only on the pages that have one. The controls stay in place: only the results are drawn again.
import { esc } from './highlight';
import { alias, aloha, convolve, mm1, queueRun, square } from './models';

const show = (n: number, digits = 2) => String(Number(n.toFixed(digits)));

/** Adds a row of controls and a live area for the result; `draw` runs now and at every change. */
function panel(root: HTMLElement, controls: string, draw: (values: number[]) => string) {
  root.insertAdjacentHTML('beforeend', `<div class="explore-controls">${controls}</div><div class="explore-result" role="status"></div>`);
  const result = root.querySelector('.explore-result')!;
  const ranges = [...root.querySelectorAll<HTMLInputElement>('input[type="range"]')];
  const again = () => {
    for (const range of ranges) range.nextElementSibling!.textContent = range.value;
    result.innerHTML = draw(ranges.map((r) => Number(r.value)));
  };
  root.addEventListener('input', again);
  again();
}
const range = (label: string, min: number, max: number, value: number, step = 1) =>
  `<label class="explore-range">${label}<input type="range" min="${min}" max="${max}" step="${step}" value="${value}"><output>${value}</output></label>`;
const list = (label: string, value: string) => `<label class="explore-list">${label}<input type="text" value="${value}" spellcheck="false"></label>`;
/** At most `most` numbers between -99 and 99, or null: what the reader is typing may not be valid yet. */
function numbers(field: HTMLInputElement, most: number): number[] | null {
  const typed = field.value.trim().split(/\s+/), all = typed.map(Number);
  return typed[0] && all.length <= most && all.every((n) => Math.abs(n) <= 99) ? all : null;
}
const chips = (state: [string, string][]) =>
  `<dl class="demo-state">${state.map(([name, value]) => `<div><dt>${name}</dt><dd>${esc(value)}</dd></div>`).join('')}</dl>`;

/* A plot 600 × 220 with x in [0, width] and y in [low, high]. */
function axes(width: number, low: number, high: number) {
  const x = (v: number) => 10 + (v / width) * 580;
  const y = (v: number) => 205 - ((v - low) / (high - low)) * 190;
  const line = (points: [number, number][], kind = '') => `<polyline class="${kind}" points="${points.map(([a, b]) => `${x(a).toFixed(1)},${y(b).toFixed(1)}`).join(' ')}"/>`;
  return {
    x,
    y,
    line,
    curve: (f: (v: number) => number, kind = '') => line(Array.from({ length: 401 }, (_, i): [number, number] => [(i / 400) * width, f((i / 400) * width)]), kind),
    draw: (label: string, body: string) =>
      `<svg class="explore-plot" viewBox="0 0 600 220" role="img" aria-label="${label}"><line class="quiet" x1="10" x2="590" y1="${y(0)}" y2="${y(0)}"/>${body}</svg>`,
  };
}

const kinds: Record<string, (root: HTMLElement) => void> = {
  aloha(root) {
    panel(root, range('Tentativi per tempo di frame, G', 0, 4, 0.5, 0.05), ([g]) => {
      const now = aloha(g);
      const p = axes(4, 0, 0.4);
      const dot = (s: number) => `<circle cx="${p.x(g)}" cy="${p.y(s)}" r="5"/>`;
      return (
        p.draw(
          `Con G ${g} passano ${show(now.pure, 3)} frame con ALOHA puro e ${show(now.slotted, 3)} con lo slotted`,
          p.curve((v) => aloha(v).pure, 'dashed') + p.curve((v) => aloha(v).slotted) + dot(now.pure) + dot(now.slotted),
        ) +
        '<p class="explore-legend">In orizzontale G da 0 a 4, in verticale S. Linea continua: slotted. Linea tratteggiata: puro.</p>' +
        chips([
          ['S, ALOHA puro', show(now.pure, 3)],
          ['S, slotted ALOHA', show(now.slotted, 3)],
          ['tentativi riusciti, puro', `${show(100 * Math.exp(-2 * g), 1)}%`],
          ['tentativi riusciti, slotted', `${show(100 * Math.exp(-g), 1)}%`],
        ])
      );
    });
  },

  // One row for each input sample: its own copy of h, delayed and scaled. The last row adds the columns.
  convolution(root) {
    panel(root, list('Ingresso x, fino a 6 numeri', '1 2 0 1') + list('Risposta all’impulso h, fino a 6 numeri', '1 0.5 0.25'), () => {
      const [x, h] = [...root.querySelectorAll<HTMLInputElement>('input[type="text"]')].map((f) => numbers(f, 6));
      if (!x || !h) return '<p>Scrivi in ogni casella da 1 a 6 numeri separati da spazi.</p>';
      const y = convolve(x, h);
      const row = (name: string, cell: (n: number) => string) => `<tr><th scope="row">${name}</th>${y.map((_, n) => cell(n)).join('')}</tr>`;
      return (
        `<div class="table-wrap" tabindex="0"><table class="sums"><thead><tr><th scope="col">istante n</th>${y.map((_, n) => `<th scope="col">${n}</th>`).join('')}</tr></thead><tbody>` +
        x.map((a, k) => row(`${show(a)} · h, da ${k}`, (n) => (h[n - k] === undefined ? '<td></td>' : `<td class="on">${show(a * h[n - k], 3)}</td>`))).join('') +
        row('uscita y', (n) => `<td>${show(y[n], 3)}</td>`) +
        '</tbody></table></div>'
      );
    });
  },

  fourier(root) {
    panel(root, range('Sinusoidi sommate', 1, 25, 1), ([count]) => {
      const p = axes(2, -1.35, 1.35);
      return (
        p.draw(`Onda quadra e somma di ${count} sinusoidi`, p.curve((t) => (t % 1 < 0.5 ? 1 : -1), 'quiet') + p.curve((t) => square(t, count))) +
        chips([
          ['frequenze', Array.from({ length: Math.min(count, 4) }, (_, i) => `${i ? 2 * i + 1 : ''}f₀`).join(', ') + (count > 4 ? `, …, ${2 * count - 1}f₀` : '')],
          ['ampiezza dell’ultima', show(4 / (Math.PI * (2 * count - 1)), 3)],
        ])
      );
    });
  },

  sampling(root) {
    panel(root, range('Frequenza del tono, kHz', 1, 12, 7) + range('Frequenza di campionamento, kHz', 2, 30, 20), ([f, fs]) => {
      const seen = alias(f, fs);
      const p = axes(1, -1.15, 1.15); // one millisecond
      const samples = Array.from({ length: fs + 1 }, (_, n) => n / fs);
      const tone = (hz: number) => (t: number) => Math.cos(2 * Math.PI * hz * t);
      return (
        p.draw(
          `Tono a ${f} kHz campionato a ${fs} kHz: appare a ${show(seen)} kHz`,
          p.curve(tone(f), 'quiet') + p.curve(tone(seen), 'dashed') + samples.map((t) => `<circle cx="${p.x(t).toFixed(1)}" cy="${p.y(tone(f)(t)).toFixed(1)}" r="4"/>`).join(''),
        ) +
        '<p class="explore-legend">Un millisecondo. In chiaro il tono vero, i punti sono i campioni, tratteggiato il tono più lento che passa per gli stessi punti.</p>' +
        chips([['serve almeno', `${2 * f} kHz`], ['frequenza apparente', `${show(seen)} kHz`]]) +
        `<p class="explore-verdict">${
          fs > 2 * f ? 'I campioni bastano: il tono apparente è quello vero.' : fs === 2 * f ? 'Caso limite: due campioni per periodo. Con questa fase cadono sui massimi, con un’altra potrebbero valere tutti zero.' : 'Aliasing: dai campioni non si può più sapere quale fosse il tono vero.'
        }</p>`
      );
    });
  },

  queue(root) {
    panel(root, range('Utilizzazione ρ', 0.1, 0.95, 0.5, 0.05), ([rho]) => {
      const mean = mm1(rho), until = 200;
      const run = queueRun(rho, until, 7);
      const top = Math.max(4, ...run.map((s) => s.n), mean.inside);
      const p = axes(until, 0, top);
      const stairs = run.flatMap((s, i): [number, number][] => [[s.t, s.n], [run[i + 1]?.t ?? until, s.n]]);
      return (
        p.draw(
          `Utenti nel sistema durante 200 tempi di servizio, al massimo ${Math.max(...run.map((s) => s.n))}`,
          p.line(stairs) + p.line([[0, mean.inside], [until, mean.inside]], 'dashed') + `<text x="12" y="14">${Math.ceil(top)}</text>`,
        ) +
        '<p class="explore-legend">Utenti nel sistema durante 200 tempi medi di servizio, in una simulazione. Tratteggiata la media della formula.</p>' +
        chips([
          ['utenti in media', show(mean.inside)],
          ['tempo nel sistema', `${show(mean.time)} servizi`],
          ['attesa in coda', `${show(mean.wait)} servizi`],
          ['sistema vuoto', `${show(100 * (1 - rho), 0)}% del tempo`],
        ])
      );
    });
  },
};

for (const root of document.querySelectorAll<HTMLElement>('.explore')) kinds[root.dataset.explore!](root);
