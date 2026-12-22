const $ = (id) => document.getElementById(id);
const STAGES = { tree: "Building the tree", fit: "Fitting the model", rates: "Scoring sites" };
const EXAMPLE = { alignment: "pkg/mhc_clustal.aln", structure: "pkg/1lk2.pdb", query: "Input_pdb_SEQRES_A", graded: "pkg/example.pdb" };
const GREENFOLD = "https://greenfold.dsdd.one";
const INPUTS = ["alignment", "query", "tree", "structure", "run"];
const GRAY = "#8d8b94";

const stillness = matchMedia("(prefers-reduced-motion: reduce)");
const systemDark = matchMedia("(prefers-color-scheme: dark)");
const phone = matchMedia("(max-width: 600px)");
const narrow = matchMedia("(max-width: 900px)");

// Contents of the optional files. The alignment lives in its text box.
const files = { structure: null, tree: null };
const names = { alignment: "", structure: "", tree: "" };
/** Where the alignment in the box was fetched from. Null once it is edited. */
let alignmentSource = null;
/** The answer of the last calculation, with the inputs it was made from. */
let result = null;
/** What is being calculated, for the bar at the top. Null when nothing is. */
let running = null;
let selected = 0;
let viewer = null;
let hero = null;

function element(tag, properties = {}, ...children) {
  const node = Object.assign(document.createElement(tag), properties);
  node.append(...children);
  return node;
}
const capitalized = (text) => text[0].toUpperCase() + text.slice(1);
const count = (number) => number.toLocaleString("en");
const isDark = () => (document.documentElement.dataset.theme ?? (systemDark.matches ? "dark" : "light")) === "dark";

// --- Views ------------------------------------------------------------------------------------

/** "start" or "results". The address names it, so the browser's Back and Forward buttons work. */
let view = "start";

function show(name) {
  view = name;
  $("start").hidden = view !== "start";
  $("report").hidden = view !== "results";
  $("return").hidden = !result;
  scrollTo(0, 0);
  if (view === "results") {
    viewer?.resize();
    viewer?.render();
  } else showHero();
  spinHero();
  showStatus();
  sync();
}

const address = (name) => (name === "results" ? "#results" : location.pathname + location.search);

function go(name) {
  if (name !== view) history.pushState(null, "", address(name));
  show(name);
}

/** Follows the address. Help and About open over the current view, which keeps its address. */
function followAddress() {
  const name = location.hash.slice(1);
  if (name === "help" || name === "about") {
    history.replaceState(null, "", address(view));
    show(view);
    openPanel(name);
    return;
  }
  const next = name === "results" && result ? "results" : "start";
  if (name === "results" && !result) history.replaceState(null, "", address(next));
  closePanel();
  show(next);
}
addEventListener("hashchange", followAddress);
addEventListener("click", (event) => {
  const link = event.target.closest?.('a[href="#help"], a[href="#about"]');
  if (!link || event.ctrlKey || event.metaKey || event.shiftKey) return;
  event.preventDefault();
  openPanel(link.hash.slice(1));
});

const PANELS = { inputs: "Inputs", help: "Help", about: "About and citations" };

/** The browser keeps the focus inside, closes on Escape and gives the focus back. */
function openPanel(name) {
  returnForm();
  $("panel-title").textContent = PANELS[name];
  for (const id of ["help", "about"]) $(id).hidden = id !== name;
  // There is one form. It moves here and back, so nothing typed is lost.
  if (name === "inputs") $("panel").append($("inputs"));
  if (!$("panel").open) $("panel").showModal();
  $("panel").scrollTop = 0;
}

function returnForm() {
  if ($("panel").contains($("inputs"))) $("slot").append($("inputs"));
}

function closePanel() {
  $("panel").close();
  returnForm();
}
$("panel").addEventListener("close", returnForm);
$("panel-close").addEventListener("click", closePanel);
$("edit").addEventListener("click", () => {
  $("options").open = true;
  openPanel("inputs");
});
$("return").addEventListener("click", () => {
  go("results");
  $("summary-title").focus({ preventScroll: true });
});
$("new").addEventListener("click", () => {
  // The results stay as they are, so leave them before the inputs change.
  go("start");
  $("protein").value = "";
  useAlignment("");
  treeChanged(null);
  structureChanged(null);
  $("own").focus({ preventScroll: true });
});

/** The bar at the top: what was or is being calculated, and what can be done with it. */
function showStatus() {
  $("status").hidden = !running && view !== "results";
  $("status").classList.toggle("running", Boolean(running));
  const [name, ...rest] = running ?? result?.labels ?? [""];
  $("what").replaceChildren(element("b", { textContent: name }), ...rest.map((text) => element("span", { textContent: text })));
  $("progress").hidden = !running;
  $("edit").hidden = $("new").hidden = Boolean(running);
}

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
  if (input === "tree" || input === "structure") $("options").open = true;
}

/** Shows a failed calculation beside the input that caused it, wherever the form is. */
function goToFailure(failure) {
  if (view === "results") openPanel("inputs");
  showFailure(failure);
  $(failure.input).focus({ preventScroll: true });
  $(`${failure.input}-error`).scrollIntoView({ block: "center" });
}

const chosenChain = () => (files.structure === null || $("chain-row").hidden ? null : $("chain").value);
/** The inputs that the scores depend on. */
const scoreInputs = () => [$("alignment").value, $("query").value, $("matrix").value, $("algorithm").value, files.tree];
/** The inputs that only decide how the scores are shown. */
const structureInputs = () => [files.structure, chosenChain()];
const same = (left, right) => left.every((value, index) => value === right[index]);

function labels() {
  const all = [names.alignment, $("query").value, `${$("algorithm").selectedOptions[0].text}, ${$("matrix").value}`];
  if (files.tree !== null) all.push(`Tree ${names.tree}`);
  if (files.structure !== null) all.push(`Structure ${names.structure}`);
  return all;
}

/** Compares the inputs with those of the results. New scores wait for the user, a new structure does not. */
function sync() {
  showOptions();
  if (!result) return;
  const stale = !running && !same(result.scored, scoreInputs());
  $("stale").textContent = stale ? "Inputs changed. These are the previous results." : "";
  $("again").hidden = !stale;
  $("run").textContent = "Calculate again";
  $("report").classList.toggle("stale", stale || Boolean(running));
  if (!stale && !running && view === "results" && !same(result.placed, structureInputs())) placeScores();
}

/** Puts the scores on the chosen structure and chain, without calculating them again. */
async function placeScores() {
  const target = result;
  const placed = structureInputs();
  target.placed = placed;
  target.labels = labels();
  showStatus();
  $("structure-error").textContent = "";
  const map = (structure, chain) => ask("map", JSON.stringify({ report: target.report, structure, chain }));
  let mapped;
  try {
    mapped = await map(...placed).catch(async (failure) => failure && { ...(await map(null, null)), failure });
  } catch {
    // Cancelled together with the worker.
  }
  if (!mapped || result !== target || target.placed !== placed) return;
  target.mapped = mapped;
  showMapped();
}

function setReady(ready) {
  $("run").disabled = $("again").disabled = !ready;
}

/** Says what is chosen under Options, which may be closed. */
function showOptions() {
  for (const id of ["algorithm", "matrix"]) $(`${id}-note`).textContent = $(id).selectedOptions[0].dataset.note;
  const chosen = [$("algorithm").selectedOptions[0].text, $("matrix").value];
  if (files.structure !== null) chosen.push("with structure");
  if (files.tree !== null) chosen.push("with tree");
  $("options-note").textContent = chosen.join(", ");
}

let alignmentVersion = 0;

/** Reads the names from the alignment, and keeps the chosen query when it is still there. */
async function alignmentChanged({ query = $("query").value || result?.scored[1], source = null, name = "Pasted alignment" } = {}) {
  alignmentSource = source;
  names.alignment = name;
  sync();
  const version = ++alignmentVersion;
  const text = $("alignment").value;
  setReady(false);
  $("alignment-clear").hidden = !text;
  for (const id of ["alignment-error", "query-error", "tree-error", "run-error", "alignment-note", "protein-note"]) $(id).textContent = "";
  let summary = null;
  if (text.trim()) {
    try {
      summary = await ask("alignment", text);
    } catch (failure) {
      if (version === alignmentVersion && failure) showFailure(failure);
    }
  }
  if (version !== alignmentVersion) return;
  const sequences = summary?.names ?? [];
  $("query").replaceChildren(...sequences.map((sequence) => new Option(sequence)));
  if (sequences.includes(query)) $("query").value = query;
  $("query-row").hidden = !summary;
  setReady(summary && !running);
  if (summary) $("alignment-note").textContent = `${summary.format}, ${count(sequences.length)} sequences, ${count(summary.columns)} columns`;
  sync();
}

async function structureChanged(text, name = "") {
  files.structure = text;
  names.structure = name;
  showOptions();
  $("structure-error").textContent = "";
  $("structure-note").textContent = name;
  $("structure-clear").hidden = text === null;
  $("chain-row").hidden = true;
  if (text === null) return sync();
  try {
    const chains = await ask("structure", text);
    if (files.structure !== text) return;
    $("chain").replaceChildren(...chains.map((chain) => new Option(chain)));
    $("chain-row").hidden = false;
  } catch (failure) {
    if (files.structure === text && failure) showFailure(failure);
  }
  if (files.structure === text) sync();
}

function treeChanged(text, name = "") {
  files.tree = text;
  names.tree = name;
  sync();
  $("tree-error").textContent = "";
  $("tree-note").textContent = name;
  $("tree-clear").hidden = text === null;
}

/** Calls `use` with the text of the file, or shows why it could not be read. */
async function readFile(file, input, use) {
  if (!file) return;
  try {
    await use(await file.text(), file.name);
  } catch (error) {
    showFailure({ input, message: `${file.name} could not be read (${error.message}). Choose the file again.` });
  }
}

/** Choosing the same file again should read it again, so the browser's own choice is cleared. */
function onChosen(id, input, use) {
  $(id).addEventListener("change", ({ target }) => {
    readFile(target.files[0], input, use);
    target.value = "";
  });
}

function useAlignment(text, name) {
  $("alignment").value = text;
  return alignmentChanged({ name });
}

let typing;
$("alignment").addEventListener("input", () => {
  setReady(false);
  clearTimeout(typing);
  typing = setTimeout(alignmentChanged, 300);
});
onChosen("alignment-file", "alignment", useAlignment);
onChosen("structure", "structure", structureChanged);
onChosen("tree", "tree", treeChanged);
// The button disappears with the file, so the focus moves to where a new one is chosen.
for (const [id, clear] of Object.entries({ alignment: () => useAlignment(""), structure: () => structureChanged(null), tree: () => treeChanged(null) })) {
  $(`${id}-clear`).addEventListener("click", () => {
    clear();
    $(id).focus();
  });
}
for (const id of ["algorithm", "query", "matrix", "chain"]) $(id).addEventListener("change", sync);

const hasFiles = (event) => event.dataTransfer?.types.includes("Files");
// Without this, a file dropped beside the box would replace the page.
for (const type of ["dragover", "drop"]) addEventListener(type, (event) => hasFiles(event) && event.preventDefault());
$("drop").addEventListener("dragover", (event) => hasFiles(event) && $("drop").classList.add("over"));
$("drop").addEventListener("dragleave", (event) => {
  if (!$("drop").contains(event.relatedTarget)) $("drop").classList.remove("over");
});
$("drop").addEventListener("drop", (event) => {
  $("drop").classList.remove("over");
  if (hasFiles(event) && !$("fields").disabled) readFile(event.dataTransfer.files[0], "alignment", useAlignment);
});

$("own").addEventListener("click", () => {
  $("inputs").scrollIntoView({ behavior: stillness.matches ? "auto" : "smooth" });
  $("alignment").focus({ preventScroll: true });
});

async function fetchText(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`${url}: ${response.status}`);
  return response.text();
}

$("example").addEventListener("click", async () => {
  $("example").disabled = true;
  try {
    const [alignment, structure] = await Promise.all([fetchText(EXAMPLE.alignment), fetchText(EXAMPLE.structure)]);
    $("alignment").value = alignment;
    treeChanged(null);
    await Promise.all([alignmentChanged({ query: EXAMPLE.query, name: "Example alignment" }), structureChanged(structure, "1LK2")]);
    $("inputs").requestSubmit();
  } catch (error) {
    showFailure({ input: "alignment", message: `The example could not be loaded (${error.message}). Reload the page.` });
  } finally {
    $("example").disabled = false;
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

/** The service version and the snapshot of the alignments, which GreenFold asks users to record. */
async function describeGreenfold(uniprot) {
  const [service, metadata] = await Promise.all(["openapi.json", `v1/msa_metadata/${encodeURIComponent(uniprot)}`].map(
    (path) => askGreenfold(path).then((response) => response.json(), () => null)));
  const version = service?.info?.version ?? "not reported";
  const snapshot = metadata?.greenfold_msa?.source_snapshot ?? "not reported";
  return `GreenFold (${GREENFOLD}), service version ${version}, snapshot ${snapshot}, unpaired A3M of ${uniprot}`;
}

async function fetchAlignment() {
  const typed = $("protein").value.trim();
  $("alignment-error").textContent = "";
  if (!typed) return showFailure({ input: "alignment", message: "Type a UniProt ID or gene name first, such as P69905." });
  const version = alignmentVersion;
  $("fetch").disabled = true;
  $("protein-note").textContent = "Fetching the alignment …";
  try {
    const { uniprot } = await (await askGreenfold(`v1/resolve?uniprot=${encodeURIComponent(typed)}`)).json();
    const [deep, origin] = await Promise.all([
      askGreenfold(`v1/download_a3m/${encodeURIComponent(uniprot)}?kind=unpaired`).then((response) => response.text()),
      describeGreenfold(uniprot),
    ]);
    const { alignment, found, suitable, kept } = await ask("select", JSON.stringify({ alignment: deep, query: uniprot }));
    // Something else went into the alignment box in the meantime.
    if (version !== alignmentVersion) return;
    $("alignment").value = alignment;
    treeChanged(null);
    const today = new Date().toISOString().slice(0, 10);
    const source = `${origin}, accessed ${today}, ${kept} of ${found} sequences selected`;
    await Promise.all([alignmentChanged({ query: uniprot, source, name: `GreenFold ${uniprot}` }), structureChanged(null)]);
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

function setRunning(what) {
  running = what;
  $("fields").disabled = Boolean(running);
  setReady(!running);
  $("example").disabled = Boolean(running);
  if (running) showProgress("tree", 0);
  showStatus();
  sync();
}

$("inputs").addEventListener("submit", async (event) => {
  event.preventDefault();
  if ($("run").disabled) return;
  for (const input of INPUTS) $(`${input}-error`).textContent = "";
  const inputs = { scored: scoreInputs(), placed: structureInputs(), labels: labels() };
  const [alignment, query, matrix, algorithm, tree] = inputs.scored;
  const [structure, chain] = inputs.placed;
  closePanel();
  setRunning(inputs.labels);
  $("cancel").focus({ preventScroll: true });
  try {
    const answer = await ask("analyze", JSON.stringify({ alignment, source: alignmentSource, query, matrix, algorithm, tree, structure, chain }));
    result = { ...answer, ...inputs };
    // The first chain is used when none was chosen.
    inputs.placed[1] = answer.mapped.mapping?.chain ?? chain;
    setRunning(null);
    // The structure view needs to be on screen to find its size.
    go("results");
    showResult();
    if (!$("panel").open) $("summary-title").focus({ preventScroll: true });
  } catch (failure) {
    setRunning(null);
    if (failure) goToFailure(failure);
    else $(view === "results" ? "edit" : "run").focus();
  }
});
$("again").addEventListener("click", () => $("inputs").requestSubmit());

// A cancelled run rejects without a failure: there is nothing to report.
$("cancel").addEventListener("click", () => restartWorker(null));

// --- Results ----------------------------------------------------------------------------------

const gradeText = (site) => `${site.grade}${site.low_confidence ? "*" : ""}`;
const siteName = (site) => `${site.residue}${site.position}`;

/** Shows a new calculation. */
function showResult() {
  const { report } = result;
  $("summary-title").textContent = report.query;
  $("facts").textContent = `${count(report.sequences)} sequences, ${count(report.sites.length)} residues`;
  const settings = {
    Algorithm: capitalized(report.algorithm),
    Matrix: report.matrix_reference,
    Tree: capitalized(report.tree_source),
    Alignment: `${count(report.sequences)} sequences, ${count(report.columns)} columns`,
    "Alignment source": report.alignment_source,
    "Gamma shape": report.alpha.toFixed(3),
    "Log-likelihood": report.log_likelihood.toFixed(2),
    "Grades set by": capitalized(report.settings.grade_rule),
    Version: `rust4site ${report.version}`,
  };
  $("settings").replaceChildren(...Object.entries(settings).filter(([, value]) => value).flatMap(([name, value]) =>
    [element("dt", { textContent: name }), element("dd", { textContent: value })]));
  selected = 0;
  showChart(report.sites);
  showTable(report.sites);
  showMapped();
}

const outputs = () => ({ ...result.files, grades: result.mapped.grades, pdb: result.mapped.pdb });

/** Shows everything that depends on the structure. */
function showMapped() {
  const { mapping, failure } = result.mapped;
  const warnings = [...result.report.warnings, ...(mapping?.warnings ?? [])];
  if (failure) {
    showFailure(failure);
    warnings.push(`The structure is not shown. ${failure.message}`);
  }
  if (mapping && !hasWebGL()) warnings.push("The structure cannot be drawn, because this browser has no WebGL. The scores and downloads are not affected.");
  $("warnings").replaceChildren(...warnings.map((text) => element("li", { textContent: text })));
  for (const button of $("exports").querySelectorAll("button")) button.hidden = !outputs()[button.dataset.file];

  const drawn = Boolean(mapping) && hasWebGL();
  $("viewer-section").hidden = !drawn;
  $("grid").classList.toggle("plain", !drawn);
  showSequence();
  if (drawn) showStructure();
  select(selected);
}

/** Residues in one row of the sequence. */
function columns() {
  if (phone.matches) return 10;
  return $("viewer-section").hidden && !narrow.matches ? 40 : 20;
}

function showSequence() {
  const width = columns();
  const cells = result.report.sites.flatMap((site, index) => {
    const cell = element("button", { type: "button", className: `site g${site.grade}`, tabIndex: -1 },
      element("b", { textContent: site.residue }), element("span", { textContent: gradeText(site) }));
    cell.dataset.index = index;
    cell.setAttribute("aria-label", `${siteName(site)}, grade ${site.grade}${site.low_confidence ? ", low confidence" : ""}`);
    return index % width ? [cell] : [element("span", { textContent: site.position }), cell];
  });
  $("sequence").style.setProperty("--columns", width);
  $("sequence").replaceChildren(...cells);
}
for (const query of [phone, narrow]) {
  query.addEventListener("change", () => {
    if (!result) return;
    showSequence();
    select(selected);
  });
}

const svg = (tag, attributes) => {
  const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [name, value] of Object.entries(attributes)) node.setAttribute(name, value);
  return node;
};

/** Height of a bar, out of 100. The slowest sites keep a sliver, so their grade stays visible. */
const barHeight = (site, fastest) => Math.max(2, (100 * site.rate) / fastest);

function showChart(sites) {
  const fastest = Math.max(...sites.map((site) => site.rate));
  $("chart-note").textContent = `Taller means faster evolution. The tallest bar is ${fastest.toFixed(1)} times the average column. `
    + "Point at a bar, a letter or the structure to find the residue in the other views.";
  const bars = Array.from({ length: 9 }, () => "");
  sites.forEach((site, index) => {
    const height = barHeight(site, fastest).toFixed(2);
    bars[site.grade - 1] += `M${index + 0.08} 100v-${height}h.84v${height}z`;
  });
  const chart = svg("svg", { viewBox: `0 0 ${sites.length} 100`, preserveAspectRatio: "none" });
  // At least a pixel for each residue. Longer proteins scroll.
  chart.style.minWidth = `${sites.length}px`;
  chart.append(...bars.map((d, index) => svg("path", { class: `g${index + 1}`, d })), svg("rect", { y: 0, width: 1, height: 100 }));
  $("chart").replaceChildren(chart);
}

function showTable(sites) {
  $("rows").replaceChildren(...sites.map((site, index) => {
    const values = [
      site.position, site.residue, gradeText(site), site.score.toFixed(3),
      `${site.score_low.toFixed(3)} to ${site.score_high.toFixed(3)}`,
      `${site.sequences_with_residue} of ${result.report.sequences}`,
      site.variety.map(([letter, times]) => `${letter} ${times}`).join(", "),
    ];
    const row = element("tr", {}, ...values.map((value) => element("td", { textContent: value })));
    row.children[2].className = `g${site.grade}`;
    row.dataset.index = index;
    return row;
  }));
}

const siteCell = (index) => $("sequence").querySelector(`[data-index="${index}"]`);

/** Scrolls only `box`: scrollIntoView would also move the page. */
function reveal(box, item, margin) {
  const top = item.offsetTop;
  if (top - margin < box.scrollTop) box.scrollTop = top - margin;
  else if (top + item.offsetHeight + margin > box.scrollTop + box.clientHeight) box.scrollTop = top + item.offsetHeight + margin - box.clientHeight;
}

/** Shows one site in every view. `from` is the view that asked, which does not scroll itself. */
function select(index, from) {
  const { report, mapped: { mapping } } = result;
  const site = report.sites[index];
  const old = siteCell(selected);
  old.tabIndex = -1;
  old.setAttribute("aria-pressed", "false");
  $("rows").children[selected].setAttribute("aria-selected", "false");
  selected = index;
  const cell = siteCell(index);
  cell.tabIndex = 0;
  cell.setAttribute("aria-pressed", "true");
  const row = $("rows").children[index];
  row.setAttribute("aria-selected", "true");
  if (from !== "sequence") reveal($("sequence"), cell, 8);
  if (from !== "table") reveal($("table"), row, 40);
  $("chart").querySelector("rect").setAttribute("x", index);

  const residue = mapping?.residues.find((r) => r.position === site.position);
  $("picked-letter").className = `g${site.grade}`;
  $("picked-letter").replaceChildren(site.residue, element("span", { textContent: site.position }));
  const kind = site.grade >= 8 ? "conserved" : site.grade <= 2 ? "variable" : "in between";
  $("picked-grade").textContent = `${siteName(site)}: grade ${gradeText(site)}, ${kind}`;
  $("picked-score").textContent = `Score ${site.score.toFixed(2)}, 25% to 75%: ${site.score_low.toFixed(2)} to ${site.score_high.toFixed(2)}`
    + `${site.low_confidence ? ", low confidence" : ""}. Found in ${site.sequences_with_residue} of ${report.sequences} sequences`
    + `${residue ? `. ${residue.name} ${residue.id} in chain ${mapping.chain}` : ""}.`;
  $("picked-mix").replaceChildren(...site.variety.map(([letter, times]) => {
    const part = element("span", { title: `${letter}: ${times}`, textContent: times / site.sequences_with_residue > 0.12 ? `${letter} ${times}` : letter });
    part.style.flexGrow = times;
    return part;
  }));
  markStructure(site, residue);
}

/** Selects on pointing, unless that site is selected already. */
function point(index, from) {
  if (index !== selected && result.report.sites[index]) select(index, from);
}

for (const type of ["pointerover", "click"]) {
  $("sequence").addEventListener(type, (event) => {
    const cell = event.target.closest(".site");
    if (cell) point(Number(cell.dataset.index), "sequence");
  });
}
$("sequence").addEventListener("keydown", (event) => {
  const last = result.report.sites.length - 1;
  const width = columns();
  const target = {
    ArrowLeft: selected - 1, ArrowRight: selected + 1, ArrowUp: selected - width, ArrowDown: selected + width, Home: 0, End: last,
  }[event.key];
  if (target === undefined) return;
  event.preventDefault();
  select(Math.min(Math.max(target, 0), last));
  siteCell(selected).focus({ preventScroll: true });
});
for (const type of ["pointermove", "click"]) {
  $("chart").addEventListener(type, (event) => {
    const { left, width } = $("chart").firstChild.getBoundingClientRect();
    point(Math.floor(((event.clientX - left) / width) * result.report.sites.length), "chart");
  });
}
$("scores").addEventListener("toggle", () => {
  if ($("scores").open) reveal($("table"), $("rows").children[selected], 40);
});
$("rows").addEventListener("click", (event) => {
  const row = event.target.closest("tr");
  if (row) point(Number(row.dataset.index), "table");
});

// --- Structure --------------------------------------------------------------------------------

const gradeColors = () => {
  const style = getComputedStyle(document.documentElement);
  return Array.from({ length: 9 }, (_, i) => style.getPropertyValue(`--g${i + 1}`).trim());
};
const residueId = (atom) => `${atom.resi}${(atom.icode ?? "").trim()}`;

let webgl;
function hasWebGL() {
  if (webgl === undefined) {
    const canvas = document.createElement("canvas");
    const context = canvas.getContext("webgl2") ?? canvas.getContext("webgl");
    webgl = Boolean(context);
    context?.getExtension("WEBGL_lose_context")?.loseContext();
  }
  return webgl;
}

function createViewer(id) {
  const view = $3Dmol.createViewer($(id), { backgroundAlpha: 0, antialias: true });
  // Transparent, so the page shows through in light and dark.
  view.setBackgroundColor(0xffffff, 0);
  return view;
}

/** The example protein beside the headline, with the grades that the build calculated. */
async function showHero() {
  if (hero || $("hero-stage").hidden) return;
  if (!hasWebGL()) {
    $("hero-stage").hidden = true;
    document.querySelector(".hero").classList.add("alone");
    return;
  }
  hero = createViewer("hero-view");
  try {
    hero.addModel(await fetchText(EXAMPLE.graded), "pdb");
  } catch {
    // Only decoration: the page works without it.
    return;
  }
  paintHero();
  hero.zoomTo({ chain: "A" });
  hero.rotate(20, "y");
  hero.render();
  spinHero();
}

function paintHero() {
  const colors = gradeColors();
  hero.setStyle({}, {});
  hero.setStyle({ chain: "A" }, { cartoon: { colorfunc: (atom) => colors[atom.b - 1] ?? GRAY, thickness: 0.5 } });
}

let paused = stillness.matches;
function spinHero() {
  $("spin").textContent = paused ? "Turn" : "Pause";
  if (!hero) return;
  if (paused || view !== "start") hero.spin(false);
  else hero.spin("y", 0.35);
}
$("spin").addEventListener("click", () => {
  paused = !paused;
  spinHero();
});

let style = "cartoon";
let mark = null;

function showStructure() {
  const { mapping, pdb } = result.mapped;
  $("viewer-note").textContent = `Chain ${mapping.chain}, ${mapping.residues.length} residues matched to the query, `
    + `${Math.round(mapping.identity * 100)}% identical. Gray parts have no score. Drag to turn, scroll to zoom.`;
  viewer ??= createViewer("viewer");
  viewer.removeAllModels();
  viewer.removeAllShapes();
  mark = null;
  viewer.addModel(pdb, "pdb");
  const pointed = (atom) => {
    const residue = mapping.residues.find((r) => r.id === residueId(atom));
    if (residue) point(residue.position - 1, "structure");
  };
  viewer.setHoverable({ chain: mapping.chain }, true, pointed, () => {});
  viewer.setHoverDuration(60);
  viewer.setClickable({ chain: mapping.chain }, true, pointed);
  viewer.resize();
  paintStructure();
  viewer.zoomTo({ chain: mapping.chain });
  viewer.render();
}

function paintStructure() {
  if (!viewer || !result?.mapped.mapping) return;
  const { chain, residues } = result.mapped.mapping;
  const palette = gradeColors();
  const colors = new Map(residues.map((r) => [r.id, palette[r.grade - 1]]));
  const colorfunc = (atom) => colors.get(residueId(atom)) ?? GRAY;
  viewer.setStyle({}, { cartoon: { color: GRAY, opacity: 0.35 } });
  // Water and other small molecules have no score, and would hide the protein.
  const scored = (atom) => !atom.hetflag || colors.has(residueId(atom));
  viewer.setStyle({ chain, predicate: scored }, style === "sphere" ? { sphere: { colorfunc } } : { cartoon: { colorfunc, thickness: 0.5 } });
  viewer.render();
}

/** A sphere and a label. The sphere alone is easily missed. */
function markStructure(site, residue) {
  if (!viewer || $("viewer-section").hidden) return;
  if (mark) viewer.removeShape(mark);
  mark = null;
  viewer.removeAllLabels();
  const atoms = residue ? viewer.selectedAtoms({ chain: result.mapped.mapping.chain, resi: Number.parseInt(residue.id, 10) }).filter((a) => residueId(a) === residue.id) : [];
  const atom = atoms.find((a) => a.atom === "CA") ?? atoms[0];
  if (atom) {
    const [ink, paper] = isDark() ? ["#000000", "#ffffff"] : ["#ffffff", "#1b1a1f"];
    mark = viewer.addSphere({ center: { x: atom.x, y: atom.y, z: atom.z }, radius: 2.2, color: paper, opacity: 0.55 });
    viewer.addLabel(siteName(site), {
      position: { x: atom.x, y: atom.y, z: atom.z }, inFront: true, fontSize: 15, fontColor: ink,
      backgroundColor: paper, backgroundOpacity: 0.92, borderRadius: 6, padding: 4, screenOffset: { x: 14, y: -14 },
    });
  }
  viewer.render();
}

$("style").addEventListener("click", ({ target }) => {
  if (!target.dataset.style) return;
  style = target.dataset.style;
  for (const button of $("style").children) button.setAttribute("aria-pressed", String(button === target));
  paintStructure();
});

// --- Colors -----------------------------------------------------------------------------------

$("palette").addEventListener("change", (event) => {
  document.documentElement.dataset.palette = event.target.value;
  paintStructure();
  if (hero) {
    paintHero();
    hero.render();
  }
});

// Light or dark follows the system, until the button is used to choose the other one.
function showTheme() {
  const dark = isDark();
  $("theme").textContent = dark ? "Light mode" : "Dark mode";
  $("dark-logo").media = dark ? "all" : "not all";
  if (result) select(selected);
}
$("theme").addEventListener("click", () => {
  const { dataset } = document.documentElement;
  const dark = !isDark();
  if (dark === systemDark.matches) delete dataset.theme;
  else dataset.theme = dark ? "dark" : "light";
  try {
    if (dataset.theme) localStorage.setItem("theme", dataset.theme);
    else localStorage.removeItem("theme");
  } catch {
    // Storage is blocked. The choice lasts until the page is closed.
  }
  showTheme();
});
systemDark.addEventListener("change", showTheme);

// --- Downloads --------------------------------------------------------------------------------

$("exports").addEventListener("click", ({ target }) => {
  const kind = target.dataset?.file;
  if (!kind) return;
  const name = result.report.query.replace(/[^\w.-]+/g, "_");
  const url = URL.createObjectURL(new Blob([outputs()[kind]], { type: "text/plain" }));
  element("a", { href: url, download: `${name}.${kind}` }).click();
  setTimeout(() => URL.revokeObjectURL(url), 10_000);
  $("exports").open = false;
});
addEventListener("click", ({ target }) => {
  if (!$("exports").contains(target)) $("exports").open = false;
});
$("exports").addEventListener("keydown", (event) => {
  if (event.key !== "Escape") return;
  $("exports").open = false;
  $("exports").querySelector("summary").focus();
});

for (const scale of document.querySelectorAll(".scale")) {
  scale.append(...Array.from({ length: 9 }, (_, i) => element("span", { className: `g${i + 1}`, textContent: i + 1 })));
}
startWorker();
showTheme();
followAddress();
// The browser may restore text after a reload.
if ($("alignment").value) alignmentChanged();
