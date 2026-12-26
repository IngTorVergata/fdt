// The models of the "Prova tu" boxes must agree with the Rust ones, or with the definition where fdt-calc has no command.
// Run with `make models`.
import { execFileSync } from 'node:child_process';
import { alias, aloha, convolve, mm1, queueRun, square } from './src/models.ts';

const calc = (...args: (string | number)[]) =>
  execFileSync('../target/debug/fdt-calc', args.map(String), { encoding: 'utf8' }).match(/-?\d+\.\d+/g)!.map(Number);
const random = (low: number, high: number) => low + Math.random() * (high - low);
function same(ours: number, theirs: number, within: number, input: unknown) {
  if (!(Math.abs(ours - theirs) <= within)) throw new Error(`${JSON.stringify(input)}: models.ts ${ours}, expected ${theirs}`);
}

for (let round = 0; round < 50; round++) {
  const g = random(0, 4);
  const [pure, slotted] = calc('aloha', g);
  same(aloha(g).pure, pure, 1e-4, { g });
  same(aloha(g).slotted, slotted, 1e-4, { g });

  const rho = random(0.05, 0.95), ours = mm1(rho);
  const [, inside, waiting, time, wait] = calc('mm1', rho, 1);
  same(ours.inside, inside, 1e-3, { rho });
  same(ours.waiting, waiting, 1e-3, { rho });
  same(ours.time, time, 1e-3, { rho });
  same(ours.wait, wait, 1e-3, { rho });

  // A convolution multiplies the polynomials that have the samples as coefficients.
  const x = Array.from({ length: 5 }, () => random(-2, 2)), h = Array.from({ length: 4 }, () => random(-2, 2)), z = random(-1, 1);
  const at = (p: number[]) => p.reduce((sum, c, k) => sum + c * z ** k, 0);
  same(at(convolve(x, h)), at(x) * at(h), 1e-9, { x, h });

  // A tone and its alias have the same samples.
  const f = random(1, 40), fs = random(2, 40);
  for (let n = 0; n < 20; n++) same(Math.cos((2 * Math.PI * alias(f, fs) * n) / fs), Math.cos((2 * Math.PI * f * n) / fs), 1e-6, { f, fs });
}
same(square(0.25, 2000), 1, 1e-3, 'square wave');
// The mean number in the queue over a long run is close to ρ/(1 − ρ).
const until = 400000, run = queueRun(0.5, until, 1);
const mean = run.reduce((sum, s, i) => sum + s.n * ((run[i + 1]?.t ?? until) - s.t), 0) / until;
same(mean, mm1(0.5).inside, 0.05, 'queue run');
console.log('Models OK: TypeScript agrees with fdt-calc and with the definitions');
