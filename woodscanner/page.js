// Runs wood_scanner.R in the visitor's browser with webR, and shows what it
// prints and draws. The method is all in wood_scanner.R; see web_driver.R.

const WEBR  = 'https://cdn.jsdelivr.net/npm/webr@0.6.1/dist/webr.js';
const PDFJS = 'https://cdn.jsdelivr.net/npm/pdfjs-dist@6.5.438/';
const HERE  = new URL('.', import.meta.url);
const WORK  = '/home/web_user/';
const DATA  = { modern: 'AllMH.tsv', fossil: 'AllFH.tsv' };

// Your GoatCounter site name, which is "abc" if your counter is at abc.goatcounter.com.
// While this is empty, no clicks are counted.
const COUNTER = 'paleonate';

const $ = id => document.getElementById(id);
const say = (id, text, error = false) => {
  $(id).textContent = text;
  $(id).classList.toggle('error', error);
};

const TITLES = {
  '2_families.pdf': 'Most similar families',
  '2_orphan_fossil_genera.pdf': 'Most similar fossil genera with no family',
  '3_phylogenetic_signal.pdf': 'Phylogenetic signal of each character',
  '4_genera.pdf': 'Most similar genera',
  '5_tree_with_signal.pdf': 'Tree, with the characters that have phylogenetic signal',
  '6_mismatches.pdf': 'Characters that differ from your wood',
};

// ---------- The InsideWood files: unlocked with the private link, or chosen by the visitor ----------

function store(mode, action) {                       // the browser's own storage
  return new Promise((resolve, reject) => {
    const open = indexedDB.open('woodscanner', 1);
    open.onupgradeneeded = () => open.result.createObjectStore('files');
    open.onerror = () => reject(open.error);
    open.onsuccess = () => {
      const request = action(open.result.transaction('files', mode).objectStore('files'));
      request.onsuccess = () => resolve(request.result);
      request.onerror = () => reject(request.error);
    };
  });
}

const data = {};
const missing = () => Object.keys(DATA).filter(kind => !data[kind]);

// The files on the site are encrypted (AES-GCM). The key is the part of the private
// link after "#key=". Browsers never send that part to the server. The unlocked data
// are kept only while the page is open.
async function unlock(name) {
  const text = new URLSearchParams(location.hash.slice(1)).get('key');
  if (!text) return undefined;
  const bytes = Uint8Array.from(atob(text.trim().replaceAll('-', '+').replaceAll('_', '/')), c => c.charCodeAt(0));
  const key   = await crypto.subtle.importKey('raw', bytes, 'AES-GCM', false, ['decrypt']);
  const reply = await fetch(new URL('data/' + name.replace('.tsv', '.bin'), HERE));
  if (!reply.ok) return undefined;
  const file  = new Uint8Array(await reply.arrayBuffer());
  const zip   = await crypto.subtle.decrypt({ name: 'AES-GCM', iv: file.slice(0, 12) }, key, file.slice(12));
  const plain = new Blob([zip]).stream().pipeThrough(new DecompressionStream('gzip'));
  return new Uint8Array(await new Response(plain).arrayBuffer());
}

async function findData() {
  for (const kind of Object.keys(DATA)) {
    try { data[kind] = await unlock(DATA[kind]); } catch { /* wrong or incomplete key */ }
    if (data[kind]) continue;
    try { data[kind] = await store('readonly', s => s.get(kind)); } catch { /* storage is off */ }
  }
  $('data-panel').hidden = missing().length === 0;
}

$('files').addEventListener('change', async event => {
  const wrong = [];
  for (const file of event.target.files) {
    const bytes = new Uint8Array(await file.arrayBuffer());
    const start = new TextDecoder().decode(bytes.slice(0, 40000)).split('\n');
    const kind  = start[0].includes('\tTaxa\t') &&
      { 'Modern Hardwood': 'modern', 'Fossil Hardwood': 'fossil' }[start[1]?.split('\t')[0]];
    if (!kind) { wrong.push(file.name); continue; }
    data[kind] = bytes;
    try { await store('readwrite', s => s.put(bytes, kind)); } catch { /* used for this visit only */ }
  }
  if (wrong.length) say('data-status', `Not an InsideWood export: ${wrong.join(', ')}`, true);
  else if (missing().length) say('data-status', `Now choose ${missing().map(k => DATA[k]).join(' and ')}.`);
  else say('data-status', 'Both files are ready.');
});

// ---------- R ----------

let webR, starting;
async function startR(tell) {
  const { WebR } = await import(WEBR);
  webR = new WebR();
  tell('Downloading R…');
  await webR.init();
  tell('Installing the R packages…');
  await webR.installPackages(['ape', 'dplyr', 'ggplot2'], { quiet: true });
  tell('Loading the script…');
  await webR.FS.mkdir(WORK + 'data').catch(() => {});
  for (const file of ['wood_scanner.R', 'web_driver.R', 'characters.csv', 'data/genus_tree.tre']) {
    const reply = await fetch(new URL(file, HERE), { cache: 'no-cache' });
    if (!reply.ok) throw new Error(`${file} is missing from the site`);
    await webR.FS.writeFile(WORK + file, new Uint8Array(await reply.arrayBuffer()));
  }
  await webR.evalRVoid(`setwd("${WORK}"); library(ape); library(dplyr); library(ggplot2); source("web_driver.R")`);
}

async function ready(tell) {
  starting ??= startR(tell).catch(error => { starting = undefined; throw error; });
  await starting;
  for (const kind of Object.keys(DATA)) {
    await webR.FS.writeFile(WORK + 'data/' + DATA[kind], data[kind].slice());
  }
}

// ---------- Show the results ----------

let pdfjs;
async function drawPdf(bytes, sheet) {
  if (!pdfjs) {
    pdfjs = await import(PDFJS + 'build/pdf.min.mjs');
    pdfjs.GlobalWorkerOptions.workerSrc = PDFJS + 'build/pdf.worker.min.mjs';
  }
  const pdf  = await pdfjs.getDocument({ data: bytes.slice(), standardFontDataUrl: PDFJS + 'standard_fonts/' }).promise;
  const page = await pdf.getPage(1);
  const size = page.getViewport({ scale: 1 });
  // Sharp on screen, but within the largest canvas that browsers allow
  const scale = Math.min(2.5, 8000 / size.height, 8000 / size.width, Math.sqrt(16e6 / (size.width * size.height)));
  const viewport = page.getViewport({ scale });
  const canvas = document.createElement('canvas');
  canvas.width = viewport.width;
  canvas.height = viewport.height;
  canvas.style.width = size.width * 1.25 + 'px';
  sheet.append(canvas);
  await page.render({ canvas, viewport }).promise;
}

const links = { 1: [], 2: [] };
async function show(part, wanted) {
  const box = $('results-' + part);
  const text = new TextDecoder().decode(await webR.FS.readFile(WORK + 'output.txt')).trim();
  const heading = document.createElement('h2');
  heading.textContent = part === 1 ? 'Results: families' : 'Results: ' + $('group').value.trim();
  const pre = document.createElement('pre');
  pre.className = 'ws-text';
  pre.tabIndex = 0;
  pre.textContent = text;
  box.append(heading, pre);

  const list = await webR.evalR('list.files("results", recursive = TRUE, full.names = TRUE)');
  const paths = (await list.toArray()).filter(path => wanted.test(path.split('/').pop())).sort();
  const downloads = document.createElement('p');
  downloads.className = 'ws-files';
  downloads.append('Download: ');
  for (const path of paths) {
    const file = path.split('/').pop();
    const bytes = await webR.FS.readFile(WORK + path);
    const link = document.createElement('a');
    link.href = URL.createObjectURL(new Blob([bytes], { type: file.endsWith('pdf') ? 'application/pdf' : 'text/csv' }));
    link.download = file;
    link.textContent = file;
    links[part].push(link.href);
    if (downloads.childNodes.length > 1) downloads.append(' · ');
    downloads.append(link);
    if (!file.endsWith('.pdf')) continue;

    const figure = document.createElement('figure');
    figure.className = 'ws-figure';
    const sheet = document.createElement('div');
    sheet.className = 'sheet';
    sheet.role = 'img';
    sheet.ariaLabel = TITLES[file] ?? file;
    const caption = document.createElement('figcaption');
    caption.textContent = TITLES[file] ?? file;
    figure.append(sheet, caption);
    box.append(figure);
    await drawPdf(bytes, sheet).catch(() => { sheet.textContent = 'This figure could not be shown. Use the download link.'; });
  }
  box.append(downloads);
}

function clear(part) {
  $('results-' + part).replaceChildren();
  links[part].splice(0).forEach(url => URL.revokeObjectURL(url));
}

// ---------- The two buttons ----------

async function run(part, start, wanted) {
  const status = 'status-' + part;
  const buttons = [$('run-1'), $('run-2')];
  await looking;
  if (missing().length) {
    $('data-panel').hidden = false;
    $('data-panel').scrollIntoView({ behavior: 'smooth' });
    return say(status, 'Choose the InsideWood files first (above).', true);
  }
  buttons.forEach(b => { b.disabled = true; });
  clear(part);
  if (part === 1) { clear(2); $('form-2').hidden = true; say('status-2', ''); }
  try {
    await ready(text => say(status, text));
    say(status, part === 1 ? 'Comparing your wood with every record…' : 'Comparing the genera and testing phylogenetic signal…');
    const problem = await webR.evalRString(await start());
    if (problem) {
      say(status, problem, true);
    } else {
      await show(part, wanted);
      say(status, 'Done. The results are below.');
      if (part === 1) $('form-2').hidden = false;
    }
  } catch (error) {
    console.error(error);
    say(status, `Something went wrong: ${error.message}. Reload the page and try again.`, true);
  } finally {
    buttons.forEach(b => { b.disabled = false; });
  }
}

const give = (name, value) => webR.objs.globalEnv.bind(name, value);

$('form-1').addEventListener('submit', event => {
  event.preventDefault();
  if (!$('features').value.trim()) return say('status-1', 'Enter the features of your wood.', true);
  run(1, async () => {
    await give('web_name', $('name').value);
    await give('web_features', $('features').value);
    await give('web_leave_out', $('leave-out').value);
    await give('web_modern_only', $('modern-only').checked);
    return 'run_part_1(web_name, web_features, web_leave_out, web_modern_only)';
  }, /^[12]_/).then(async () => {
    if ($('form-2').hidden) return;
    const names = await (await webR.evalR('sort(unique(families$family))')).toArray();
    $('families').replaceChildren(...names.map(n => new Option(n, n)));
  });
});

$('form-2').addEventListener('submit', event => {
  event.preventDefault();
  if (!$('group').value.trim()) return say('status-2', 'Write a family or genus.', true);
  run(2, async () => {
    await give('web_group', $('group').value);
    return 'run_part_2(web_group)';
  }, /^[3-6]_/);
});

$('example').addEventListener('click', () => {
  $('features').value = '1 3 11 13 22 30 36 43 52 56 61 65 79 83 89 98 102v 104 106v 115 120';
  $('name').value = 'Robinia zirkelii';
  $('leave-out').value = 'Robinia zirkelii';
  $('group').value = 'Fabaceae';
});

// ---------- Count clicks to InsideWood ----------

// Sends only a label for the link, such as "insidewood/search". Every click counts once.
function countClick(event) {
  const link = event.target.closest?.('a[href]');
  if (!link || event.button > 1) return;             // left and middle clicks only
  const { hostname, pathname } = link;
  const label = hostname === 'insidewood.lib.ncsu.edu' ? 'insidewood' + pathname
    : hostname === 'www.lib.ncsu.edu' && pathname.startsWith('/giving') ? 'donate' : '';
  if (!label) return;
  const click = new URLSearchParams({ p: label, t: label, e: 'true', ns: 'true', rnd: Math.random().toString(36).slice(2) });
  navigator.sendBeacon(`https://${COUNTER}.goatcounter.com/count?${click}`);
}

if (COUNTER) {
  $('count-note').hidden = false;
  document.addEventListener('click', countClick);
  document.addEventListener('auxclick', countClick);
}

const looking = findData();
window.addEventListener('hashchange', () => location.reload());
