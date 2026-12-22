const $ = (id) => document.getElementById(id);
const STAGES = { tree: "Building the tree", fit: "Fitting the model", rates: "Scoring sites" };
const EXAMPLE = { alignment: "pkg/mhc_clustal.aln", structure: "pkg/1lk2.pdb", query: "Input_pdb_SEQRES_A" };
const GREENFOLD = "https://greenfold.dsdd.one/v1";
const INPUTS = ["alignment", "query", "tree", "structure", "run"];

// Contents of the optional files. The alignment lives in its text box.
const files = { structure: null, tree: null };
let result = null;
let selected = 0;
let viewer = null;

// --- Pages ------------------------------------------------------------------------------------

/** Shows the page named in the address, so the browser's Back button works. */
function showPage() {
  const names = ["input", "results", "help", "about"];
  const name = names.find((n) => location.hash === `#${n}`) ?? "input";
  for (const n of names) $(`page-${n}`).hidden = n !== name;
  for (const link of document.querySelectorAll("nav a")) {
    if (link.hash === `#${name}`) link.setAttribute("aria-current", "page");
    else link.removeAttribute("aria-current");
  }
  scrollTo(0, 0);
  if (name === "results") {
    viewer?.resize();
    viewer?.render();
  }
}
addEventListener("hashchange", showPage);

// --- Worker -----------------------------------------------------------------------------------

let worker;
let pending = new Map();
let nextId = 0;

function startWorker() {
  worker = new Worker("worker.js", { type: "module" });
  worker.onmessage = ({ data }) => {
    if (data.stage) return showProgress(data.stage, data.share);
    const { resolve, reject } = pending.get(data.id);
    pending.delete(data.id);
    if (data.failure) reject(data.failure);
    else resolve(data.result);
  };
  worker.onerror = () => {
    const failure = { input: "run", message: "The calculation stopped unexpectedly. The alignment may need more memory than the browser allows." };
    restartWorker(failure);
  };
}

function restartWorker(failure) {
  worker.terminate();
  const waiting = pending;
  pending = new Map();
  startWorker();
  for (const { reject } of waiting.values()) reject(failure);
}

function ask(task, text) {
  return new Promise((resolve, reject) => {
    pending.set(++nextId, { resolve, reject });
    worker.postMessage({ id: nextId, task, text });
  });
}

// --- Inputs -----------------------------------------------------------------------------------

function showFailure({ input, message }) {
  $(`${input}-error`).textContent = message;
}

function inputsChanged() {
  if (!result) return;
  $("stale").hidden = false;
  $("results").classList.add("stale");
}

let alignmentVersion = 0;

/** Reads the names from the alignment, and keeps the chosen query when it is still there. */
async function alignmentChanged(preferred = $("query").value) {
  inputsChanged();
  const version = ++alignmentVersion;
  const text = $("alignment").value;
  $("run").disabled = true;
  for (const id of ["alignment-error", "query-error", "tree-error", "run-error", "alignment-note", "protein-note"]) $(id).textContent = "";
  let summary = null;
  if (text.trim()) {
    try {
      summary = await ask("alignment", text);
    } catch (failure) {
      if (version === alignmentVersion) showFailure(failure);
    }
  }
  if (version !== alignmentVersion) return;
  const names = summary?.names ?? [];
  $("query").replaceChildren(...names.map((name) => new Option(name)));
  if (names.includes(preferred)) $("query").value = preferred;
  $("query").disabled = !summary;
  $("run").disabled = !summary;
  if (summary) $("alignment-note").textContent = `${summary.format}, ${names.length} sequences, ${summary.columns} columns`;
}

async function structureChanged(text, name = "") {
  inputsChanged();
  files.structure = text;
  $("structure-error").textContent = "";
  $("structure-note").textContent = name;
  $("structure-clear").hidden = text === null;
  $("chain-row").hidden = true;
  if (text === null) return;
  try {
    const chains = await ask("structure", text);
    if (files.structure !== text) return;
    $("chain").replaceChildren(...chains.map((chain) => new Option(chain)));
    $("chain-row").hidden = false;
  } catch (failure) {
    if (files.structure === text) showFailure(failure);
  }
}

function treeChanged(text) {
  inputsChanged();
  files.tree = text;
  $("tree-error").textContent = "";
  $("tree-clear").hidden = text === null;
}

function matrixChanged() {
  $("matrix-note").textContent = $("matrix").selectedOptions[0].dataset.note;
}

/** Calls `use` with the text of the chosen file, or shows why it could not be read. */
async function readChosen(event, input, use) {
  const [file] = event.target.files;
  if (!file) return;
  try {
    await use(await file.text(), file.name);
  } catch (error) {
    showFailure({ input, message: `${file.name} could not be read (${error.message}). Choose the file again.` });
  }
}

let typing;
$("alignment").addEventListener("input", () => {
  $("run").disabled = true;
  clearTimeout(typing);
  typing = setTimeout(alignmentChanged, 300);
});
$("alignment-file").addEventListener("change", (event) =>
  readChosen(event, "alignment", (text) => {
    $("alignment").value = text;
    return alignmentChanged();
  }));
$("structure").addEventListener("change", (event) => readChosen(event, "structure", (text) => structureChanged(text)));
$("tree").addEventListener("change", (event) => readChosen(event, "tree", treeChanged));
$("structure-clear").addEventListener("click", () => {
  $("structure").value = "";
  structureChanged(null);
});
$("tree-clear").addEventListener("click", () => {
  $("tree").value = "";
  treeChanged(null);
});
$("matrix").addEventListener("change", matrixChanged);
for (const id of ["query", "matrix", "chain"]) $(id).addEventListener("change", inputsChanged);
for (const radio of document.getElementsByName("algorithm")) radio.addEventListener("change", inputsChanged);

$("example").addEventListener("click", async () => {
  try {
    const [alignment, structure] = await Promise.all(
      [EXAMPLE.alignment, EXAMPLE.structure].map(async (url) => {
        const response = await fetch(url);
        if (!response.ok) throw new Error(`${url}: ${response.status}`);
        return response.text();
      }));
    for (const id of ["alignment-file", "structure", "tree"]) $(id).value = "";
    $("alignment").value = alignment;
    treeChanged(null);
    await Promise.all([alignmentChanged(EXAMPLE.query), structureChanged(structure, "Example: 1LK2")]);
  } catch (error) {
    showFailure({ input: "alignment", message: `The example could not be loaded (${error.message}). Reload the page.` });
  }
});

/** Asks GreenFold. Its own message explains most failures best. */
async function askGreenfold(path) {
  let response;
  try {
    response = await fetch(`${GREENFOLD}/${path}`, { credentials: "omit", referrerPolicy: "no-referrer", signal: AbortSignal.timeout(90_000) });
  } catch (error) {
    throw new Error(error.name === "TimeoutError" ? "GreenFold took too long to answer. Try again later." : "GreenFold could not be reached. Check your connection, or provide your own alignment.");
  }
  if (response.ok) return response;
  const detail = await response.json().then((body) => body.detail, () => null);
  throw new Error(typeof detail === "string" ? `GreenFold: ${detail}` : `GreenFold answered with an error (${response.status}). Try again later.`);
}

async function fetchAlignment() {
  const typed = $("protein").value.trim();
  $("alignment-error").textContent = "";
  if (!typed) return showFailure({ input: "alignment", message: "Type a UniProt ID or gene name first, such as P69905." });
  const version = alignmentVersion;
  $("fetch").disabled = true;
  $("protein-note").textContent = "Fetching the alignment …";
  try {
    const { uniprot } = await (await askGreenfold(`resolve?uniprot=${encodeURIComponent(typed)}`)).json();
    const deep = await (await askGreenfold(`download_a3m/${encodeURIComponent(uniprot)}?kind=unpaired`)).text();
    const { alignment, found, suitable, kept } = await ask("select", JSON.stringify({ alignment: deep, query: uniprot }));
    // Something else went into the alignment box in the meantime.
    if (version !== alignmentVersion) return;
    for (const id of ["alignment-file", "structure", "tree"]) $(id).value = "";
    $("alignment").value = alignment;
    treeChanged(null);
    await Promise.all([alignmentChanged(uniprot), structureChanged(null)]);
    const count = (n) => n.toLocaleString("en");
    $("protein-note").textContent = `${uniprot} from GreenFold: ${count(found)} sequences found, ${count(suitable)} suitable, ${count(kept)} used.`;
  } catch (failure) {
    if (version !== alignmentVersion) return;
    $("protein-note").textContent = "";
    showFailure({ input: "alignment", message: failure?.message ?? "Fetching was cancelled." });
  } finally {
    $("fetch").disabled = false;
  }
}
$("fetch").addEventListener("click", fetchAlignment);
$("protein").addEventListener("keydown", (event) => {
  if (event.key !== "Enter") return;
  // Enter would otherwise start the calculation.
  event.preventDefault();
  if (!$("fetch").disabled) fetchAlignment();
});

// --- Running ----------------------------------------------------------------------------------

function showProgress(stage, share) {
  $("stage").textContent = `${STAGES[stage]} …`;
  $("bar").value = share;
}

function setRunning(running) {
  $("fields").disabled = running;
  $("run").disabled = running;
  $("cancel").hidden = !running;
  $("progress").hidden = !running;
  if (running) showProgress("tree", 0);
}

$("inputs").addEventListener("submit", async (event) => {
  event.preventDefault();
  if ($("run").disabled) return;
  for (const input of INPUTS) $(`${input}-error`).textContent = "";
  setRunning(true);
  $("cancel").focus();
  const request = {
    alignment: $("alignment").value,
    query: $("query").value,
    matrix: $("matrix").value,
    algorithm: document.querySelector("[name=algorithm]:checked").value,
    tree: files.tree,
    structure: files.structure,
    chain: files.structure === null || $("chain-row").hidden ? null : $("chain").value,
  };
  try {
    result = await ask("analyze", JSON.stringify(request));
    setRunning(false);
    // The structure view needs its page on screen to find its size.
    history.pushState(null, "", "#results");
    showPage();
    showResult();
    $("summary-title").focus({ preventScroll: true });
  } catch (failure) {
    setRunning(false);
    if (failure) showFailure(failure);
    $("run").focus();
  }
});

// A cancelled run rejects without a failure: there is nothing to report.
$("cancel").addEventListener("click", () => restartWorker(null));

// --- Results ----------------------------------------------------------------------------------

function element(tag, properties = {}, ...children) {
  const node = Object.assign(document.createElement(tag), properties);
  node.append(...children);
  return node;
}

const gradeText = (site) => `${site.grade}${site.low_confidence ? "*" : ""}`;
const capitalized = (text) => text[0].toUpperCase() + text.slice(1);

function showResult() {
  const { report, mapping, structure_failure: structureFailure, files: outputs } = result;
  $("empty").hidden = true;
  $("stale").hidden = true;
  $("results").classList.remove("stale");
  $("report").hidden = false;

  $("summary-title").textContent = report.query;
  const settings = {
    Algorithm: capitalized(report.algorithm),
    Matrix: report.matrix,
    Tree: capitalized(report.tree_source),
    Alignment: `${report.sequences} sequences, ${report.columns} columns`,
    "Gamma shape": report.alpha.toFixed(3),
    "Log-likelihood": report.log_likelihood.toFixed(2),
    "Grades set by": capitalized(report.settings.grade_rule),
  };
  $("settings").replaceChildren(...Object.entries(settings).map(([name, value]) =>
    element("div", {}, element("dt", { textContent: name }), element("dd", { textContent: value }))));
  const warnings = [...report.warnings, ...(mapping?.warnings ?? [])];
  if (structureFailure) {
    showFailure(structureFailure);
    warnings.push(`The structure is not shown. ${structureFailure.message}`);
  }
  $("warnings").replaceChildren(...warnings.map((text) => element("li", { textContent: text })));
  for (const button of $("exports").querySelectorAll("button")) button.hidden = !outputs[button.dataset.file];

  showSequence(report.sites);
  showTable(report.sites);
  showStructure();
  select(0, false);
}

function showSequence(sites) {
  const blocks = [];
  for (let start = 0; start < sites.length; start += 10) {
    const cells = sites.slice(start, start + 10).map((site, offset) => {
      const cell = element("button", { type: "button", className: `site g${site.grade}`, tabIndex: -1 },
        element("b", { textContent: site.residue }), element("span", { textContent: gradeText(site) }));
      cell.dataset.index = start + offset;
      cell.setAttribute("aria-label", `${site.residue}${site.position}, grade ${site.grade}${site.low_confidence ? ", low confidence" : ""}`);
      return cell;
    });
    blocks.push(element("div", { className: "block" }, element("span", { textContent: start + 1 }), element("div", {}, ...cells)));
  }
  $("sequence").replaceChildren(...blocks);
}

function showTable(sites) {
  $("rows").replaceChildren(...sites.map((site, index) => {
    const values = [
      site.position, site.residue, gradeText(site), site.score.toFixed(3),
      `${site.score_low.toFixed(3)} to ${site.score_high.toFixed(3)}`,
      `${site.sequences_with_residue} of ${result.report.sequences}`,
      site.variety.map(([letter, count]) => `${letter} ${count}`).join(", "),
    ];
    const row = element("tr", {}, ...values.map((value) => element("td", { textContent: value })));
    row.children[2].className = `g${site.grade}`;
    row.dataset.index = index;
    return row;
  }));
}

const siteCell = (index) => $("sequence").querySelector(`[data-index="${index}"]`);

/** Marks one site in the sequence, the table and the structure. */
function select(index, scroll = true) {
  const site = result.report.sites[index];
  const old = siteCell(selected);
  if (old) {
    old.tabIndex = -1;
    old.setAttribute("aria-pressed", "false");
  }
  $("rows").children[selected]?.setAttribute("aria-selected", "false");
  selected = index;
  const cell = siteCell(index);
  cell.tabIndex = 0;
  cell.setAttribute("aria-pressed", "true");
  const row = $("rows").children[index];
  row.setAttribute("aria-selected", "true");
  // Scrolls only the table: scrollIntoView would also move the page.
  if (scroll) $("table").scrollTop = row.offsetTop - $("table").clientHeight / 2;

  const residue = result.mapping?.residues.find((r) => r.position === site.position);
  $("selected").textContent = `${site.residue}${site.position}: grade ${gradeText(site)}, score ${site.score.toFixed(3)}, `
    + `found in ${site.sequences_with_residue} of ${result.report.sequences} sequences`
    + (residue ? `, ${residue.name} ${residue.id} in chain ${result.mapping.chain}` : "");
  colorStructure(residue?.id);
}

$("sequence").addEventListener("click", (event) => {
  const cell = event.target.closest(".site");
  if (cell) select(Number(cell.dataset.index));
});
$("sequence").addEventListener("keydown", (event) => {
  const last = result.report.sites.length - 1;
  const target = {
    ArrowLeft: selected - 1, ArrowRight: selected + 1, ArrowUp: selected - 10, ArrowDown: selected + 10, Home: 0, End: last,
  }[event.key];
  if (target === undefined) return;
  event.preventDefault();
  select(Math.min(Math.max(target, 0), last));
  siteCell(selected).focus();
});
$("rows").addEventListener("click", (event) => {
  const row = event.target.closest("tr");
  if (row) select(Number(row.dataset.index), false);
});

// --- Structure --------------------------------------------------------------------------------

const cssColor = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const residueId = (atom) => `${atom.resi}${(atom.icode ?? "").trim()}`;
/** The page color as the browser resolves it; `light-dark()` itself means nothing to the viewer. */
const panelColor = () => getComputedStyle($("table")).backgroundColor;

function showStructure() {
  const { mapping, files: outputs } = result;
  $("viewer-section").hidden = !mapping;
  if (!mapping) return;
  $("viewer-note").textContent = `Chain ${mapping.chain}, ${mapping.residues.length} residues matched to the query, `
    + `${Math.round(mapping.identity * 100)}% identical. Gray parts have no score. Drag to turn, scroll to zoom.`;
  try {
    viewer ??= $3Dmol.createViewer($("viewer"), { backgroundColor: panelColor() });
    viewer.removeAllModels();
    viewer.addModel(outputs.pdb, "pdb");
    viewer.setClickable({ chain: mapping.chain }, true, (atom) => {
      const residue = result.mapping.residues.find((r) => r.id === residueId(atom));
      if (residue) select(residue.position - 1);
    });
    colorStructure();
    viewer.zoomTo({ chain: mapping.chain });
    viewer.render();
  } catch (error) {
    viewer = null;
    $("viewer-note").textContent = `The structure cannot be drawn (${error.message}). This needs WebGL. The scores and downloads are not affected.`;
  }
}

function colorStructure(selectedId) {
  if (!viewer || !result.mapping) return;
  const { chain, residues } = result.mapping;
  const colors = new Map(residues.map((r) => [r.id, cssColor(`--g${r.grade}`)]));
  const colorfunc = (atom) => colors.get(residueId(atom)) ?? "#808080";
  viewer.setStyle({}, { cartoon: { color: "#808080", opacity: 0.5 } });
  viewer.setStyle({ chain }, { cartoon: { colorfunc } });
  if (selectedId) {
    const number = Number.parseInt(selectedId, 10);
    viewer.addStyle({ chain, resi: number, predicate: (atom) => residueId(atom) === selectedId }, { stick: { colorfunc, radius: 0.3 } });
  }
  viewer.render();
}

$("palette").addEventListener("change", (event) => {
  document.documentElement.dataset.palette = event.target.value;
  if (result) select(selected, false);
});
// Light or dark follows the system, until the box is set to the other one.
const systemDark = matchMedia("(prefers-color-scheme: dark)");
function showTheme() {
  const { theme } = document.documentElement.dataset;
  const dark = theme ? theme === "dark" : systemDark.matches;
  $("dark").checked = dark;
  $("dark-logo").media = dark ? "all" : "not all";
  viewer?.setBackgroundColor(panelColor());
}
$("dark").addEventListener("change", ({ target }) => {
  const { dataset } = document.documentElement;
  if (target.checked === systemDark.matches) delete dataset.theme;
  else dataset.theme = target.checked ? "dark" : "light";
  try {
    if (dataset.theme) localStorage.setItem("theme", dataset.theme);
    else localStorage.removeItem("theme");
  } catch {
    // Storage is blocked. The choice lasts until the page is closed.
  }
  showTheme();
});
systemDark.addEventListener("change", showTheme);
showTheme();

// --- Downloads --------------------------------------------------------------------------------

$("exports").addEventListener("click", ({ target }) => {
  const kind = target.dataset?.file;
  if (!kind) return;
  const name = result.report.query.replace(/[^\w.-]+/g, "_");
  const url = URL.createObjectURL(new Blob([result.files[kind]], { type: "text/plain" }));
  element("a", { href: url, download: `${name}.${kind}` }).click();
  setTimeout(() => URL.revokeObjectURL(url), 10_000);
});

$("scale").append(...Array.from({ length: 9 }, (_, i) => element("span", { className: `g${i + 1}`, textContent: i + 1 })));
matrixChanged();
showPage();
startWorker();
// The browser may restore text after a reload.
if ($("alignment").value) alignmentChanged();
