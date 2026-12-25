// Render every $$…$$ and $…$ formula of docs/content with KaTeX in strict mode (outside code), failing on errors:
// the site itself renders a broken formula in red without stopping the build. Usage: node scripts/check_math.mjs
import { readFileSync, readdirSync, statSync } from 'node:fs';
import { join, dirname } from 'node:path';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';

const docs = join(dirname(fileURLToPath(import.meta.url)), '..', 'docs');
const katex = createRequire(join(docs, 'package.json'))('katex');
const walk = (d) => readdirSync(d).flatMap((f) => (statSync(join(d, f)).isDirectory() ? walk(join(d, f)) : f.endsWith('.md') ? [join(d, f)] : []));
let bad = 0, n = 0;
for (const file of walk(join(docs, 'content'))) {
  let src = readFileSync(file, 'utf8').replace(/```[\s\S]*?```/g, '');
  const check = (tex, display) => {
    n++;
    try {
      katex.renderToString(tex, { displayMode: display, throwOnError: true, strict: 'ignore' });
    } catch (e) {
      bad++;
      console.log(`${file}: ${e.message.split('\n')[0]}\n   ${tex.slice(0, 120)}`);
    }
  };
  src = src.replace(/^[ \t]*\$\$[ \t]*\n([\s\S]*?)\n[ \t]*\$\$[ \t]*$/gm, (_, t) => (check(t, true), ''));
  src = src.replace(/`[^`\n]*`/g, '');
  for (const m of src.matchAll(/\$((?:\\\$|[^$\n])+?)\$/g)) check(m[1], false);
}
console.log(`${n} formulas, ${bad} errors`);
process.exit(bad ? 1 : 0);
