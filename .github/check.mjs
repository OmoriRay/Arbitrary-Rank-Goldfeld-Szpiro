import assert from 'node:assert/strict';
import { closeSync, openSync, readdirSync, readFileSync, unlinkSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { inflateSync } from 'node:zlib';
import { execFileSync, spawnSync } from 'node:child_process';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const read = path => readFileSync(path, 'latin1');
const title = 'Arbitrary-Rank Goldfeld-Szpiro Bounds, Real-Period Normalization, and Regulator Cancellation for Elliptic Curves over Q';
const version = '3.0.0';
const date = 'December 29, 2026';
const isoDate = '2026-12-29';
const author = 'omoriray';

function checkTree(dir) {
  for (const entry of readdirSync(dir, { withFileTypes: true })) {
    if (dir === '.' && entry.name === '.git') continue;
    const path = join(dir, entry.name);
    assert.match(entry.name, /^[\x20-\x7e]+$/, path);
    if (entry.isDirectory()) checkTree(path);
    else {
      assert(entry.isFile(), 'Unexpected filesystem entry ' + path);
      assert.doesNotMatch(read(path), /[^\t\n\r\x20-\x7e]/,
        path + ' contains non-ASCII or control bytes. After Tectonic run node scripts/ascii-pdf.mjs');
    }
  }
}

// Compare the page drawing commands, ignoring timestamps and compression.
function pages(pdf, byline) {
  assert.doesNotMatch(pdf, /[^\t\n\r\x20-\x7e]/);
  assert(pdf.startsWith('%PDF-1.5\n%ASCII\n') && pdf.endsWith('%%EOF\n'));
  const streams = [...pdf.matchAll(/\nstream\n([\da-f\n]+)>\nendstream/g)]
    .map(m => inflateSync(Buffer.from(m[1].replaceAll('\n', ''), 'hex')).toString('latin1'));
  const hex = value => Buffer.from('\ufeff' + value, 'utf16le').swap16().toString('hex');
  assert(streams.some(s => s.includes('/Title<' + hex(title) + '>/Author<' + hex(byline) + '>')),
    'PDF title or author mismatch');
  const content = streams.filter(s => s.includes(' BT '));
  assert(content.length, 'Missing PDF pages');
  return content;
}

function checkPaper(path) {
  const src = read(path);
  assert.doesNotMatch(src, /check\s*\.\s*mjs|\.github/i, 'Infrastructure in ' + path);
  const tex = src.replaceAll('\r\n', '\n').replace(/(?<!\\)%.*/g, '');
  assert.match(tex, /hypertexnames=false/);
  assert.match(tex, /scripts\/verify\\_bounds\.py/);
  assert.match(tex, /\\tag\{EF\}/);
  const matches = pattern => Array.from(tex.matchAll(pattern), m => m[1]);
  const labels = matches(/\\label\{([^}]+)\}/g);
  const refs = matches(/\\(?:ref|eqref|pageref|autoref|nameref)\*?\{([^}]+)\}/g);
  const keys = matches(/\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}/g);
  const cites = matches(/\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g)
    .flatMap(group => group.split(',').map(key => key.trim()));
  assert(labels.length && keys.length, path);
  assert.equal(new Set(labels).size, labels.length, 'Duplicate label in ' + path);
  assert.equal(new Set(keys).size, keys.length, 'Duplicate bibliography key in ' + path);
  assert.deepEqual(refs.filter(k => !labels.includes(k)), [], 'Undefined references in ' + path);
  assert.deepEqual(cites.filter(k => !keys.includes(k)), [], 'Missing citations in ' + path);
  assert.deepEqual(keys.filter(k => !cites.includes(k)), [], 'Uncited entries in ' + path);
  for (const key of ['main', 'intermediate', 'cancel', 'period', 'height', 'analytic', 'ef',
    'ball', 'fullball', 'fine', 'allheight', 'transfer', 'decay', 'box']) {
    assert(labels.includes(key), 'Missing label ' + key);
  }
  assert.deepEqual(matches(/pdftitle=\{([^}]*)\}/g), [title]);
  const titles = matches(/\\title(?:\[[^\]]*\])?\{([^}]*)\}/g);
  assert.deepEqual(titles.map(t => t.replace('$\\Q$', 'Q').replaceAll('\n', ' ')), [title]);
  assert.deepEqual(matches(/\\date\{([^}]*)\}/g), [date + ' (v' + version + ')']);
  assert.deepEqual(matches(/pdfauthor=\{([^}]*)\}/g), [author]);
  assert.deepEqual(matches(/\\author\{([^}]*)\}/g), [author]);
  const pdf = path.replace(/\.tex$/, '.pdf');
  const log = read(path.replace(/\.tex$/, '.log'));
  const build = read(path.replace(/\.tex$/, '.build.log'));
  assert.doesNotMatch(log + '\n' + build, /(^!|warning:|error:|overfull|underfull|undefined (references|citations)|missing character)/im, path);
  const rebuilt = pages(read(pdf), author);
  const count = /Output written on [^\n]*\((\d+) pages/.exec(log);
  assert(count && Number(count[1]) === rebuilt.length, 'TeX and PDF page counts differ');
  if (process.argv.includes('--compare-head')) {
    const snapshot = pdf + '.' + process.pid + '.head.log';
    const fd = openSync(snapshot, 'wx');
    try {
      execFileSync('git', ['cat-file', 'blob', 'HEAD:' + pdf], { stdio: ['ignore', fd, 'inherit'] });
      assert.deepEqual(rebuilt, pages(read(snapshot), author), 'Stale pages in ' + pdf);
    } finally {
      closeSync(fd);
      unlinkSync(snapshot);
    }
  }

  const heading = '\\subsection{Methodology and AI Assistance Disclosure}';
  assert.equal(src.split(heading).length, 2);
  assert.deepEqual(src.match(/^% (?:BEGIN|END)_DISCLOSURE$/gm),
    ['% BEGIN_DISCLOSURE', '% END_DISCLOSURE']);
  const block = /% BEGIN_DISCLOSURE\r?\n([\s\S]+?)\r?\n% END_DISCLOSURE/.exec(src);
  assert(block && block[1].includes('OpenAI') && block[1].includes('Codex'));
  assert.doesNotMatch(block[1], /\\(?:begin|end|section|subsection|bibitem|label)\b/);
  const sections = [...src.matchAll(/^\\subsection\*?\{.*\}$/gm)];
  assert.equal(sections[0][0], heading);
  assert.equal(sections[1][0], '\\subsection{Notation and hypotheses}');
  assert.equal(src.slice(sections[0].index, sections[1].index).replaceAll('\r\n', '\n'),
    heading + '\n' + block[0].replaceAll('\r\n', '\n') + '\n\n');
  assert(block[1].includes(author + ' directed the project and is solely responsible'));
  console.log(path + ' has ' + labels.length + ' labels and ' + keys.length + ' cited entries, ' + rebuilt.length + ' pages');
  return { rendered: rebuilt, source: src.replaceAll('\r\n', '\n') };
}

// File descriptors avoid restricted Windows child-process pipes.
const env = {
  ...process.env,
  FONTCONFIG_FILE: join(process.cwd(), '.github/fonts.conf'),
  SOURCE_DATE_EPOCH: String(Date.parse(isoDate + 'T00:00:00Z') / 1000),
};
for (const edition of ['main', 'tlms-submission']) {
  const base = 'paper/' + edition;
  const fd = openSync(base + '.build.log', 'w');
  const run = spawnSync('tectonic', ['--keep-logs', base + '.tex'], { env, stdio: ['ignore', fd, fd] });
  closeSync(fd);
  if (run.error) throw run.error;
  const output = read(base + '.build.log');
  assert.equal(run.status, 0, output);
  assert.doesNotMatch(output, /warning:|error:|overfull|underfull|undefined (references|citations)/i);
  console.log(base + '.tex compiled without diagnostics');
}
await import('../scripts/ascii-pdf.mjs');
checkTree('.');
const main = checkPaper('paper/main.tex');
const journal = checkPaper('paper/tlms-submission.tex');
assert.deepEqual(journal.rendered, main.rendered, 'Different PDF page commands');
assert.equal(journal.source, main.source.replace('\\author{omoriray}',
  '\\author{omoriray}\n% \\address{[Institution and postal address]}\n% \\email{[Corresponding author\'s email]}'),
  'Manuscripts differ outside the journal contact fields');
const metadata = JSON.parse(read('.zenodo.json'));
assert.equal(metadata.title, title);
assert.equal(metadata.version, version);
assert.equal(metadata.publication_date, isoDate);
assert.deepEqual(metadata.creators, [{ name: author }]);
assert(metadata.keywords.includes('Goldfeld-Szpiro conjecture'));
assert.equal(metadata.license, 'cc-by-4.0');
const readme = read('README.md').split(/\r?\n/);
assert.equal(readme[0], '# ' + title);
assert(readme[2].includes('paper/main.pdf'));
assert.equal(readme[4], 'Version ' + version + ', ' + date + '.');
assert.equal(readme[6], '**Sole responsible author** ' + author);
const cff = read('CITATION.cff').replaceAll('\r\n', '\n');
assert.deepEqual(cff.match(/^ *title:.*$/gm), ['title: "' + title + '"', '  title: "' + title + '"']);
assert.deepEqual(cff.match(/^ *version:.*$/gm), ['version: "' + version + '"']);
assert.deepEqual(cff.match(/^date-released:.*$/gm), ['date-released: "' + isoDate + '"']);
assert.deepEqual(cff.match(/^abstract:.*$/gm), ['abstract: "' + readme[8] + '"']);
assert(metadata.description.startsWith(readme[8] + ' '));
assert.deepEqual(cff.match(/^ *notes:.*$/gm), ['  notes: "Preprint v' + version + ', ' + date + '."']);
assert.deepEqual(cff.match(/^ *authors:\n(?: +- .*\n)+/gm),
  ['authors:\n  - family-names: "' + author + '"\n', '  authors:\n    - family-names: "' + author + '"\n']);
console.log('ASCII, metadata and edition sync passed');

assert.match(metadata.description, /OpenAI Codex.*Section 1\.1/);
execFileSync('python', ['-I', '-B', 'scripts/verify_bounds.py'], { stdio: 'inherit' });
console.log('All checks passed.');
