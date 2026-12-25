// Tiny regex highlighter for the languages shown on the site and in the docs.
const ALIAS: Record<string, string> = { rs: 'rust', bash: 'sh', shell: 'sh', console: 'sh', zsh: 'sh', py: 'python' };
const LANG: Record<string, [string, string][]> = {
  rust: [
    ['c', '//.*'],
    ['s', `b?"(?:\\\\.|[^"\\\\])*"|b?'(?:\\\\.|[^'\\\\])'`],
    ['m', '\\b[a-z_]\\w*!'],
    ['k', '\\b(?:as|break|const|continue|crate|else|enum|fn|for|if|impl|in|let|loop|match|mod|move|mut|pub|ref|return|self|Self|static|struct|super|trait|type|unsafe|use|where|while|true|false)\\b'],
    ['t', '\\b(?:u8|u16|u32|u64|usize|i8|i16|i32|i64|isize|f32|f64|bool|char|str)\\b|\\b[A-Z][A-Za-z0-9]*[a-z][A-Za-z0-9]*\\b'],
    ['f', '\\b[a-z_]\\w*(?=\\()'],
    ['n', '\\b0x[\\da-fA-F_]+\\b|\\b\\d[\\d_]*(?:\\.\\d+)?\\b'],
  ],
  toml: [
    ['c', '#.*'],
    ['s', `"[^"]*"|'[^']*'`],
    ['k', '^\\s*\\[[^\\]]+\\]'],
    ['f', '^\\s*[\\w.-]+(?=\\s*=)'],
    ['n', '\\b\\d+\\b|\\btrue\\b|\\bfalse\\b'],
  ],
  python: [
    ['c', '#.*'],
    ['s', `"""[\\s\\S]*?"""|f?"[^"\\n]*"|f?'[^'\\n]*'`],
    ['k', '\\b(?:import|from|def|return|if|elif|else|for|in|while|with|as|not|and|or|is|None|True|False|lambda|class)\\b'],
    ['f', '\\b[a-z_]\\w*(?=\\()'],
    ['n', '\\b\\d+\\b'],
  ],
  sh: [
    ['c', '(?:^|\\s)#.*'],
    ['s', `'[^']*'|"[^"]*"`],
    ['f', '^\\s*(?:sudo\\s+)?[A-Za-z][\\w.-]*'],
    ['k', '(?<=\\s)--?[\\w-]+(?:=\\S+)?|\\b[A-Z_]+=\\S+'],
  ],
};
export const esc = (s: string) => s.replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]!);
/** The code `src` as HTML, with tokens of the known languages wrapped in `tok-*` spans and everything escaped. */
export function highlight(src: string, lang: string) {
  const rules = LANG[ALIAS[lang] ?? lang];
  if (!rules) return esc(src);
  const re = new RegExp(rules.map(([, r]) => `(${r})`).join('|'), 'gm');
  let out = '';
  let last = 0;
  for (const m of src.matchAll(re)) {
    const i = m.slice(1).findIndex((g) => g !== undefined);
    out += esc(src.slice(last, m.index)) + `<span class="tok-${rules[i][0]}">${esc(m[0])}</span>`;
    last = m.index! + m[0].length;
  }
  return out + esc(src.slice(last));
}
