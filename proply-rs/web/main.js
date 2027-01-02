// proply-rs browser demo: design a propeller entirely in the browser.
//
// The WebAssembly designer runs in a dedicated worker (designer.js) —
// this file only sends design requests and renders the results, so the
// page stays responsive while a design runs (longer without "plate
// polars": real XFOIL polars are computed in-wasm).
//
// The 3D preview (viewer.js) loads on demand: three.js and
// occt-import-js only start downloading when the model preview runs,
// not on every design.

// The parameter cards for the design JSON (forms.js): pure compose/sync
// logic plus the localStorage persistence of the design parameters.
import { buildForm, composeDesign, readForm, syncForm, loadStored, saveStored } from './forms.js';
import { ABOUT_HTML } from './about.js';
// The build label "yyyy-mm-dd.xx" (last commit date + per-day build
// number), regenerated with `make build-date` — see the Makefile.
import { BUILD } from './build.js';

const $ = (id) => document.getElementById(id);

$('build-line').textContent = `build ${BUILD}`;
$('about-content').innerHTML = ABOUT_HTML;

const DEFAULT_PARAMS = {
  name: 'browser_demo',
  altitude: 0.0,
  forward_airspeed: 3.0,
  motor_Kv: 1900,
  motor_volts: 11.0,
  motor_no_load_current: 0.5,
  motor_winding_resistance: 0.405,
  blades: 3,
  radius: '68 mm',
  tip_chord: '5 mm',
  scimitar_percent: 0.0,
  trailing_edge: '0.25 mm',
  center_hole: '1.5 mm',
  hub_radius: '6 mm',
  hub_depth: '6 mm',
  chord_spline_n: 3,
  // Mechanical-thickness law parameters (the Mechanical card).
  mech_thickness: false,
  modulus: '3 GPa',
  deflection_fraction: 0.05,
  thickness_floor: 0.06,
  // The design loop: the lifting-line design is the
  // default (the `--lifting-line` CLI flag); `bem: false` is explicit
  // so the JSON carries exactly one selected loop.
  bem: false,
  lifting_line: true,
  element_count: 10,
  n: 12,
};

const APP_TABS = ['design', 'results', 'model', 'about'];
let activeTab = 'design';
let worker = null;
let busyTimer = null;
let viewer = null; // viewer.js module, imported on the first preview load
let latestStep = null; // STEP text of the most recent completed design
let previewDirty = false; // latestStep not yet rendered into the 3D viewer
let previewLoading = false;
let designParams = null; // current design JSON (parsed); the forms compose it
let paramsDebounce = null;

function activateTab(name) {
  if (!APP_TABS.includes(name)) return;
  activeTab = name;
  for (const tab of APP_TABS) {
    const btn = $(`tabbtn-${tab}`);
    const panel = $(`tab-${tab}`);
    const on = tab === name;
    btn.classList.toggle('active', on);
    btn.setAttribute('aria-selected', String(on));
    panel.classList.toggle('active', on);
    if (on) btn.scrollIntoView({ block: 'nearest', inline: 'nearest' });
  }
  try {
    history.replaceState(null, '', name === 'design' ? location.pathname + location.search : `#${name}`);
  } catch {
    // history unavailable (e.g. sandboxed iframe): tab switch still works
  }
  if (name === 'model' && latestStep && previewDirty && !previewLoading) {
    showPreview();
  }
}

for (const btn of document.querySelectorAll('.app-tab')) {
  btn.addEventListener('click', () => activateTab(btn.dataset.tab));
}
for (const btn of document.querySelectorAll('[data-goto]')) {
  btn.addEventListener('click', () => activateTab(btn.dataset.goto));
}
activateTab(location.hash.slice(1));

async function viewerModule() {
  if (!viewer) {
    viewer = await import('./viewer.js');
  }
  return viewer;
}

function setStatus(text) {
  $('status-text').textContent = text;
  $('status-text').title = '';
}

/// Show/hide the spinner.  While busy, the status line ticks with the
/// elapsed time (the design itself runs silently in the worker).
function setBusy(busy, label = '') {
  $('spinner').style.visibility = busy ? 'visible' : 'hidden';
  if (busy) {
    const t0 = performance.now();
    setStatus(label);
    busyTimer = setInterval(() => {
      setStatus(`${label} — ${((performance.now() - t0) / 1000).toFixed(1)} s elapsed`);
    }, 100);
  } else if (busyTimer !== null) {
    clearInterval(busyTimer);
    busyTimer = null;
  }
}

function setDesignControls({ running, ready }) {
  $('design').disabled = !ready || running;
  $('stop').disabled = !running;
  $('clear-cache').disabled = running;
}

function resetPreview(noteText) {
  $('preview').disabled = !latestStep;
  $('download-step-3d').disabled = !latestStep;
  $('preview').textContent = latestStep ? 'Reload 3D preview' : 'Show 3D preview';
  const note = $('viewer-note');
  if (note) {
    note.textContent = noteText;
    note.style.display = '';
  }
}

function boot(message = 'loading WebAssembly (worker)…') {
  setStatus(message);
  setDesignControls({ running: false, ready: false });
  const w = new Worker('designer.js', { type: 'module' });
  worker = w;
  w.onmessage = (ev) => {
    if (w !== worker) return; // a terminated worker from an earlier run
    const msg = ev.data;
    if (msg.type === 'ready') {
      setStatus(`ready — cache: ${msg.hydrated} polars hydrated`);
      setDesignControls({ running: false, ready: true });
    } else if (msg.type === 'design-complete') {
      render(msg);
    } else if (msg.type === 'design-error') {
      setBusy(false);
      setStatus(`design failed: ${msg.message}`);
      console.error(msg.message);
      latestStep = null;
      resetPreview('Run a design to preview the propeller here.');
      setDesignControls({ running: false, ready: true });
    } else if (msg.type === 'cache-cleared') {
      setStatus('cache cleared — next design runs cold');
    }
  };
  w.onerror = (e) => {
    if (w !== worker) return;
    setBusy(false);
    setStatus(`worker failed: ${e.message || e}`);
    setDesignControls({ running: false, ready: false });
  };
}

/// Stop the running design.  `session.design()` blocks the worker thread
/// until it finishes, so a message cannot interrupt it: terminate the
/// worker and boot a fresh one.  Polars already computed were persisted
/// per sweep to IndexedDB and are re-hydrated by the new worker.
function stopDesign() {
  if (worker) {
    worker.terminate();
    worker = null;
  }
  setBusy(false);
  latestStep = null;
  resetPreview('Run a design to preview the propeller here.');
  boot('stopped — restarting worker and reloading cached polars…');
}

function render(msg) {
  $('yaml').textContent = msg.yaml;
  const blob = new Blob([msg.step], { type: 'text/plain' });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = `${msg.name}.step`;
  a.textContent = `Download ${msg.name}.step (${(msg.step.length / 1024).toFixed(0)} kB)`;
  $('step-link').replaceChildren(a);

  latestStep = msg.step;
  $('metric-thrust').textContent = msg.thrust.toFixed(2);
  $('metric-torque').textContent = msg.torque.toFixed(3);
  $('metric-rpm').textContent = msg.rpm.toFixed(0);
  $('metric-power').textContent = (msg.torque * msg.rpm * 2 * Math.PI / 60).toFixed(1);
  $('results-meta').textContent =
    `Completed in ${msg.elapsed.toFixed(1)} s · ${msg.newPolars} new polars cached (${msg.totalPolars} total)`;
  const warning = $('warning-banner');
  warning.classList.toggle('hidden', !msg.warning);
  warning.textContent = msg.warning || '';
  $('results-empty').classList.add('hidden');
  $('results-content').classList.remove('hidden');

  if (viewer) {
    viewer.clearStep();
  }
  previewDirty = true;
  resetPreview('Click "Show 3D preview" or switch tabs to view the propeller.');

  setBusy(false);
  let status =
    `done in ${msg.elapsed.toFixed(1)} s — thrust ${msg.thrust.toFixed(2)} N, ` +
    `torque ${msg.torque.toFixed(3)} N·m at ${msg.rpm.toFixed(0)} rpm, ` +
    `power at the operating point ${(msg.torque * msg.rpm * 2 * Math.PI / 60).toFixed(1)} W; ` +
    `${msg.newPolars} new polars cached (${msg.totalPolars} total)`;
  if (msg.warning) {
    // The design could not absorb the demanded torque; say so up front
    // instead of presenting an unmatched design as a success.
    status = `⚠ ${msg.warning} — ${status}`;
    $('status-text').title = msg.warning;
  }
  setStatus(status);
  setDesignControls({ running: false, ready: true });
  activateTab('results');
}

function runDesign() {
  let params;
  try {
    params = JSON.parse($('params').value);
  } catch (e) {
    setStatus(`invalid design JSON: ${e}`);
    activateTab('design');
    return;
  }
  params.plate = $('plate').checked;

  setDesignControls({ running: true, ready: true });
  latestStep = null;
  previewDirty = true;
  if (viewer) {
    viewer.clearStep(); // the on-screen model no longer matches this run
  }
  resetPreview('designing…');
  setBusy(true, 'designing… (runs in background worker)');
  worker.postMessage({ type: 'design', params });
}

function clearCache() {
  worker.postMessage({ type: 'clear-cache' });
}

/// Tessellate and display the most recent design's STEP in the 3D window.
/// The viewer module (and with it three.js + occt-import-js) is only
/// loaded on first use.
async function showPreview() {
  if (!latestStep || previewLoading) return;
  previewLoading = true;
  previewDirty = false;
  const btn = $('preview');
  btn.disabled = true;
  const note = $('viewer-note');
  note.textContent = 'tessellating the STEP model…';
  note.style.display = '';
  try {
    const v = await viewerModule();
    await v.showStep(latestStep, $('viewer'), note);
    btn.textContent = 'Reload 3D preview';
  } finally {
    previewLoading = false;
    btn.disabled = !latestStep;
  }
}

/// The textarea is the source of truth for running a design; the cards
/// edit it, and hand-edits re-sync the cards.  Every change is persisted
/// to localStorage so a design survives reloads.
function writeParams(params) {
  designParams = params;
  $('params').value = JSON.stringify(params, null, 2);
  saveStored(params);
}

function onFormInput() {
  writeParams(composeDesign(designParams, readForm(formInputs)));
}

function onParamsInput() {
  clearTimeout(paramsDebounce);
  paramsDebounce = setTimeout(() => {
    try {
      writeParams(JSON.parse($('params').value));
      syncForm(formInputs, designParams);
    } catch {
      // invalid JSON in the textarea: leave the cards and storage alone
      // (runDesign reports the parse error on Design)
    }
  }, 300);
}

const formInputs = buildForm($('design-forms'));
writeParams(loadStored() ?? DEFAULT_PARAMS);
syncForm(formInputs, designParams);
$('design-forms').addEventListener('input', onFormInput);
$('params').addEventListener('input', onParamsInput);
$('design').addEventListener('click', runDesign);
$('stop').addEventListener('click', stopDesign);
$('clear-cache').addEventListener('click', clearCache);
$('preview').addEventListener('click', showPreview);
$('download-step-3d').addEventListener('click', () => {
  const a = document.querySelector('#step-link a');
  if (a) a.click();
});
$('copy-yaml').addEventListener('click', async () => {
  const btn = $('copy-yaml');
  try {
    await navigator.clipboard.writeText($('yaml').textContent);
    btn.textContent = 'Copied!';
  } catch {
    btn.textContent = 'Select & copy below';
  }
  setTimeout(() => { btn.textContent = 'Copy YAML'; }, 1600);
});
boot();
