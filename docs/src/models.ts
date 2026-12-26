// The models the "Prova tu" boxes run in the browser. check-models.ts compares them with fdt-calc and with the definitions.

/** Throughput of pure and slotted ALOHA for `g` attempts per frame time (crates/networks/mac). */
export const aloha = (g: number) => ({ pure: g * Math.exp(-2 * g), slotted: g * Math.exp(-g) });

/** Discrete convolution: y[n] = Σ x[k] h[n − k]. */
export function convolve(x: number[], h: number[]): number[] {
  const y = Array<number>(x.length + h.length - 1).fill(0);
  x.forEach((a, k) => h.forEach((b, m) => (y[k + m] += a * b)));
  return y;
}

/** Where a tone at `f` appears once sampled at `fs`: its distance from the nearest multiple of `fs`. */
export const alias = (f: number, fs: number) => Math.abs(f - fs * Math.round(f / fs));

/** The square wave of amplitude 1 and period 1, rebuilt with its first `count` odd harmonics. */
export const square = (t: number, count: number) =>
  Array.from({ length: count }, (_, i) => 2 * i + 1).reduce((sum, k) => sum + (4 / (Math.PI * k)) * Math.sin(2 * Math.PI * k * t), 0);

/** Mean values of the M/M/1 queue, times in units of the mean service time (crates/teletraffic/queueing). */
export const mm1 = (rho: number) => ({ inside: rho / (1 - rho), waiting: rho ** 2 / (1 - rho), time: 1 / (1 - rho), wait: rho / (1 - rho) });

/** One run of the M/M/1 queue: the instants at which the number inside changes. The same seed gives the same run. */
export function queueRun(rho: number, until: number, seed: number): { t: number; n: number }[] {
  const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
  const steps = [{ t: 0, n: 0 }];
  for (let t = 0, n = 0; ; ) {
    const rate = rho + (n > 0 ? 1 : 0);
    t -= Math.log(random()) / rate;
    if (t >= until) return steps;
    n += random() < rho / rate ? 1 : -1;
    steps.push({ t, n });
  }
}
