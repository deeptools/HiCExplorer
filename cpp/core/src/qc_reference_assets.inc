// Stylesheet rules and script of the reference-based cards of hicQC_report.html
// (hicx/qc_reference_report.hpp). Included into qc_reference_report.cpp; the
// script is wrapped in an HTML comment by its caller, so it must not contain
// the character sequences that open or close one.

const char* const kReferenceCss = R"CSS(
.qc-ctl { display:flex; flex-wrap:wrap; gap:10px 18px; align-items:flex-end; margin:0 0 12px; padding:10px 14px;
  background:var(--surface-2); border:1px solid var(--border); border-radius:12px; font-size:.82rem; }
.qc-ctl label { display:flex; flex-direction:column; gap:3px; color:var(--muted); font-weight:600; }
.qc-ctl select, .qc-ctl input { font:inherit; font-weight:400; color:var(--text); background:var(--surface);
  border:1px solid var(--border); border-radius:8px; padding:.35em .6em; max-width:20em; }
.qc-cellpick { display:flex; gap:6px; flex-wrap:wrap; }
.qc-counts { color:var(--muted); font-size:.78rem; }
table.qc-reftable { border-collapse:collapse; width:100%; font-size:.84rem; }
table.qc-reftable th {
  background:var(--surface-2); color:var(--muted); text-transform:uppercase; font-size:.69rem; letter-spacing:.04em;
  font-weight:700; padding:.6em .9em; border-bottom:1px solid var(--border); text-align:left; vertical-align:bottom;
}
table.qc-reftable td { background:var(--surface); color:var(--text); padding:.5em .9em;
  border-bottom:1px solid var(--border); vertical-align:top; }
table.qc-reftable tr:last-child td { border-bottom:0; }
table.qc-reftable th.qc-num, table.qc-reftable td.qc-num { text-align:right; }
table.qc-reftable td.qc-num { font-variant-numeric:tabular-nums; }
td.qc-mlabel { font-weight:600; }
tr.qc-subrow td.qc-mlabel { padding-left:2em; font-weight:500; }
.qc-basis { display:block; font-weight:400; font-size:.72rem; color:var(--muted); }
.qc-n { display:block; text-transform:none; letter-spacing:0; font-weight:400; }
.qc-pctl { display:block; font-size:.72rem; color:var(--muted); font-weight:400; }
.qc-val { font-weight:600; }
td.qc-pub { font-size:.76rem; color:var(--muted); max-width:18em; }
.qc-key { display:inline-block; width:.7em; height:.7em; border-radius:2px; margin-right:.45em; background:var(--c5); }
.qc-key.c0 { background:var(--c0); } .qc-key.c1 { background:var(--c1); } .qc-key.c2 { background:var(--c2); }
.qc-key.c3 { background:var(--c3); } .qc-key.c4 { background:var(--c4); } .qc-key.c5 { background:var(--c5); }
.qc-hist { position:relative; display:flex; align-items:flex-end; gap:1px; width:190px; height:44px;
  border-bottom:1px solid var(--border); }
.qc-hist i { display:block; flex:1 1 0; min-height:1px; background:var(--muted); opacity:.5; }
.qc-hist b { position:absolute; top:0; bottom:0; width:2px; margin-left:-1px; background:var(--c5); }
.qc-hist b.c0 { background:var(--c0); } .qc-hist b.c1 { background:var(--c1); } .qc-hist b.c2 { background:var(--c2); }
.qc-hist b.c3 { background:var(--c3); } .qc-hist b.c4 { background:var(--c4); } .qc-hist b.c5 { background:var(--c5); }
.qc-diag-sample { display:flex; align-items:center; font-size:.98rem; margin:16px 0 8px; overflow-wrap:anywhere; }
.qc-diag { background:var(--surface-2); border:1px solid var(--border); border-radius:12px; padding:12px 16px;
  margin:0 0 12px; }
.qc-diag h4 { margin:0 0 4px; font-size:.95rem; }
.qc-diag p, .qc-diag ul { font-size:.86rem; margin:0; }
.qc-diag ul { padding-left:1.2em; }
.qc-diag p.qc-rule { font-size:.74rem; color:var(--muted); margin:0 0 4px; }
.qc-diag p.qc-h { font-size:.72rem; text-transform:uppercase; letter-spacing:.06em; color:var(--muted);
  font-weight:700; margin:8px 0 2px; }
p.qc-nodiag { font-size:.86rem; color:var(--muted); margin:0 0 12px; }
)CSS";

const char* const kReferenceScript = R"JS(
var NM = MET.length, NS = S.length;
var NUCLEASE = {'micro-c': 1, 'omni-c': 1, 'dnase-hic': 1};
var CLS = {GOOD: 'qc-pass', BORDERLINE: 'qc-warn', POOR: 'qc-fail'};
var MIN_REF = 5;

function byId(id) { return document.getElementById(id); }
function esc(s) {
  return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}
function fmt(m, v) {
  if (v === null || !isFinite(v)) { return 'n/a'; }
  return MET[m].x ? (v >= 0 ? '+' : '') + v.toFixed(1) + ' pp' : v.toFixed(1) + '%';
}
function qparam(name) {
  var m = new RegExp('[?&]' + name + '=([^&]*)').exec(location.search);
  return m ? decodeURIComponent(m[1].replace(/\+/g, ' ')) : null;
}
function indexOf(list, name) {
  for (var i = 0; i < list.length; i++) { if (list[i] === name) { return i; } }
  return -1;
}
function indexOfLower(list, name) {
  name = name.toLowerCase();
  for (var i = 0; i < list.length; i++) { if (list[i].toLowerCase() === name) { return i; } }
  return -1;
}
function rowsFor(p, g, c) {
  var out = [];
  for (var i = 0; i < D.r.length; i++) {
    var r = D.r[i];
    if ((p < 0 || r[1] === p) && (g < 0 || r[0] === g) && (c < 0 || r[2] === c)) { out.push(r); }
  }
  return out;
}
function colOf(rows, m) {
  var out = [];
  for (var i = 0; i < rows.length; i++) { if (rows[i][3 + m] !== null) { out.push(rows[i][3 + m]); } }
  return out;
}
function median(values) {
  var n = values.length;
  if (!n) { return null; }
  var a = values.slice().sort(function (x, y) { return x - y; });
  return n % 2 === 1 ? a[(n - 1) / 2] : (a[n / 2 - 1] + a[n / 2]) / 2;
}
// The percentile and the verdict of a value in a reference column; the
// verdict follows from integer comparisons, as in the C++ of the report.
function judge(values, v, worstHigh) {
  var n = values.length;
  if (v === null || n < MIN_REF) { return {ok: false, pct: 0, vd: null}; }
  var le = 0, bad = 0;
  for (var i = 0; i < n; i++) {
    var x = values[i];
    if (x <= v) { le++; }
    if (worstHigh ? x >= v : x <= v) { bad++; }
  }
  var vd = bad * 10 <= n ? 'POOR' : (bad * 4 <= n ? 'BORDERLINE' : 'GOOD');
  return {ok: true, pct: Math.floor(100 * le / n + 0.5), vd: vd};
}
function cellHtml(m, v, j) {
  var h = '<span class="qc-val">' + fmt(m, v) + '</span> <span class="qc-badge ' + (j.vd ? CLS[j.vd] : 'qc-unknown') +
    '">' + (j.vd ? j.vd : 'N/A') + '</span>';
  if (j.ok) { h += '<span class="qc-pctl">percentile ' + j.pct + '</span>'; }
  return h;
}
function wq(j) { return j.vd === 'BORDERLINE' || j.vd === 'POOR'; }
function applies(id, s, J, protocol) {
  var v = S[s].v, nuc = NUCLEASE[protocol] === 1;
  var K = {valid: 0, loss: 1, unmapped: 2, not_unique: 3, low_mapq: 4, same_fragment: 5, duplicated: 6, trans: 7,
    short: 8, long: 9, inward: 10, outward: 11};
  function g(k) { return v[K[k]]; }
  function gt(x, t) { return x !== null && x > t; }
  function ge(x, t) { return x !== null && x >= t; }
  function lt(x, t) { return x !== null && x < t; }
  if (id === 'random_ligation') { return wq(J[K.trans]); }
  if (id === 'digestion_ligation') {
    return wq(J[K.same_fragment]) || (!nuc && gt(g('same_fragment'), 20)) || ge(g('inward'), 5);
  }
  if (id === 'self_circles') { return ge(g('outward'), 5); }
  if (id === 'low_complexity') { return wq(J[K.duplicated]) || gt(g('duplicated'), 35); }
  if (id === 'insert_or_reads') { return gt(g('unmapped'), 10) || wq(J[K.unmapped]); }
  if (id === 'short_range') { return wq(J[K.short]) && !nuc; }
  if (id === 'long_range_low') { return wq(J[K.long]) || lt(g('long'), 15); }
  if (id === 'nuclease_notes') { return nuc; }
  return false;
}
function listHtml(items) {
  var h = '<ul>';
  for (var i = 0; i < items.length; i++) { h += '<li>' + esc(items[i]) + '</li>'; }
  return h + '</ul>';
}
function diagHtml(d) {
  var h = '<div class="qc-diag" data-d="' + esc(d.id) + '"><h4>' + esc(d.title) + '</h4><p class="qc-rule">Rule: ' +
    esc(d.trigger) + '</p>';
  h += '<p class="qc-h">Likely causes</p>' + listHtml(d.causes);
  h += '<p class="qc-h">Actions</p>' + listHtml(d.actions);
  h += '<p class="qc-h">Evidence</p><p>' + esc(d.evidence) + '</p>';
  h += '<p class="qc-h">Sources</p><ul class="qc-refs">';
  for (var i = 0; i < d.refs.length; i++) {
    var r = RF[d.refs[i]];
    h += '<li><a href="' + esc(r.u) + '" target="_blank" rel="noopener">' + esc(r.l) + '</a></li>';
  }
  return h + '</ul></div>';
}

// The chosen reference: protocol and genome indices (-1 for all, or any), the
// cell type as typed or chosen.
var st = {p: -1, g: -1, cell: OPT.cell};
var qp = qparam('qcProtocol'), qg = qparam('qcGenome'), qc = qparam('qcCell');
if (qp === null) { qp = OPT.protocol; }
if (qg === null) { qg = OPT.genome; }
if (qc !== null) { st.cell = qc; }
st.p = qp === 'any' ? -1 : indexOf(D.p, qp);
st.g = qg === 'any' ? -1 : indexOf(D.g, qg);

var table = byId('reference-table');
if (!table) { return; }
var rowOfMetric = {};
var trs = table.querySelectorAll('tbody tr');
for (var t = 0; t < trs.length; t++) { rowOfMetric[trs[t].getAttribute('data-m')] = trs[t]; }

// The histogram column, drawn by the script only.
var headRow = table.querySelector('thead tr');
var hth = document.createElement('th');
hth.textContent = 'Reference distribution';
headRow.appendChild(hth);
var histCells = [];
for (var m = 0; m < NM; m++) {
  var td = document.createElement('td');
  td.className = 'qc-histcell';
  var box = document.createElement('div');
  box.className = 'qc-hist';
  td.appendChild(box);
  rowOfMetric[MET[m].k].appendChild(td);
  histCells.push(box);
}
function drawHist(box, m, values) {
  while (box.firstChild) { box.removeChild(box.firstChild); }
  var n = values.length;
  if (n < 2) { return; }
  var a = values.slice().sort(function (x, y) { return x - y; });
  var lo = a[Math.floor(0.01 * (n - 1))], hi = a[Math.ceil(0.99 * (n - 1))];
  var s;
  for (s = 0; s < NS; s++) {
    var sv = S[s].v[m];
    if (sv !== null) { lo = Math.min(lo, sv); hi = Math.max(hi, sv); }
  }
  if (hi <= lo) { hi = lo + 1; }
  var bins = [], b, i;
  for (b = 0; b < 24; b++) { bins.push(0); }
  for (i = 0; i < n; i++) {
    b = Math.floor((a[i] - lo) / (hi - lo) * 24);
    bins[Math.min(23, Math.max(0, b))]++;
  }
  var top = Math.max.apply(null, bins);
  for (b = 0; b < 24; b++) {
    var bar = document.createElement('i');
    bar.style.height = (100 * bins[b] / top) + '%';
    bar.title = bins[b] + ' libraries';
    box.appendChild(bar);
  }
  for (s = 0; s < NS; s++) {
    var v = S[s].v[m];
    if (v === null) { continue; }
    var mark = document.createElement('b');
    mark.className = 'c' + (s % 6);
    mark.style.left = (100 * Math.min(1, Math.max(0, (v - lo) / (hi - lo)))) + '%';
    mark.title = S[s].l + ': ' + fmt(m, v);
    box.appendChild(mark);
  }
}

function setCard(id, word) {
  var h2 = byId(id);
  if (!h2) { return; }
  var title = {pass: 'pass', warn: 'warn', fail: 'fail'}[word] || 'not judged';
  var cls = {pass: 'pass', warn: 'warn', fail: 'fail'}[word] || 'info';
  h2.classList.remove('pass', 'warn', 'fail', 'info');
  h2.classList.add(cls);
  var span = h2.querySelector('span.title');
  if (span) { span.textContent = span.textContent.replace(/: [a-z ]+$/, ': ' + title); }
  var a = document.querySelector('div.summary a[href="#' + id + '"]');
  if (a) { a.className = cls; a.title = title; }
}

var cellSearch = byId('qc-cell-search'), cellSel = byId('qc-sel-cell');
var protSel = byId('qc-sel-protocol'), genSel = byId('qc-sel-genome');

function update() {
  var protocol = st.p < 0 ? 'any' : D.p[st.p];
  var cellIdx = st.cell ? indexOfLower(D.c, st.cell) : -1;
  var refRows = rowsFor(st.p, st.g, -1);
  var cellRows = cellIdx >= 0 ? rowsFor(-1, st.g, cellIdx) : [];
  var showCell = cellRows.length >= MIN_REF;
  var info = refRows.length + ' libraries, protocol ' + (st.p < 0 ? 'all' : D.p[st.p]) + ', genome ' +
    (st.g < 0 ? 'any' : D.g[st.g]);
  if (st.cell) {
    info += '; cell type ' + st.cell + ': ';
    if (cellIdx < 0) { info += 'no library of this name'; } else {
      info += cellRows.length + ' libraries';
      if (cellRows.length < MIN_REF) { info += ' (fewer than ' + MIN_REF + ', no cell-type median)'; }
    }
  }
  byId('qc-refinfo').textContent = 'Reference: ' + info + '.';
  var counts = byId('qc-counts');
  if (counts) {
    counts.textContent = refRows.length + ' libraries match the protocol and genome' +
      (cellIdx >= 0 ? '; ' + cellRows.length + ' have the cell type ' + D.c[cellIdx] : '');
  }
  var nref = table.querySelector('.qc-n[data-n="ref"]'), ncell = table.querySelector('.qc-n[data-n="cell"]');
  if (nref) { nref.textContent = refRows.length + ' libraries'; }
  if (ncell) { ncell.textContent = cellRows.length + ' libraries'; }
  var hiddenCols = table.querySelectorAll('[data-col="cell"]');
  for (var i = 0; i < hiddenCols.length; i++) { hiddenCols[i].hidden = !showCell; }

  var J = [], s, m, worst = 0;
  for (s = 0; s < NS; s++) { J.push([]); }
  for (m = 0; m < NM; m++) {
    var refCol = colOf(refRows, m), tr = rowOfMetric[MET[m].k];
    tr.querySelector('td[data-ref="ref"]').textContent = fmt(m, median(refCol));
    tr.querySelector('td[data-ref="cell"]').textContent = showCell ? fmt(m, median(colOf(cellRows, m))) : 'n/a';
    for (s = 0; s < NS; s++) {
      var j = judge(refCol, S[s].v[m], MET[m].h === 1);
      J[s].push(j);
      tr.querySelector('td[data-s="' + s + '"]').innerHTML = cellHtml(m, S[s].v[m], j);
      if (j.vd) { worst = Math.max(worst, {GOOD: 1, BORDERLINE: 2, POOR: 3}[j.vd]); }
    }
    drawHist(histCells[m], m, refCol);
  }
  setCard('reference', ['', 'pass', 'warn', 'fail'][worst]);

  var anyDiag = false;
  for (s = 0; s < NS; s++) {
    var list = document.querySelector('div.qc-diaglist[data-s="' + s + '"]');
    var h = '', shown = 0;
    for (i = 0; i < DG.length; i++) {
      if (applies(DG[i].id, s, J[s], protocol)) {
        h += diagHtml(DG[i]) + '\n';
        shown++;
        if (DG[i].id !== 'nuclease_notes') { anyDiag = true; }
      }
    }
    if (!shown) { h = '<p class="qc-nodiag">No diagnosis applies to this sample against the selected reference.</p>\n'; }
    list.innerHTML = h;
  }
  setCard('diagnosis', anyDiag ? 'warn' : 'pass');
}

function fillCellOptions() {
  var needle = cellSearch.value.toLowerCase(), counts = {}, i;
  for (i = 0; i < D.r.length; i++) {
    var r = D.r[i];
    if (st.g < 0 || r[0] === st.g) { counts[r[2]] = (counts[r[2]] || 0) + 1; }
  }
  var keep = st.cell ? indexOfLower(D.c, st.cell) : -1, names = [];
  for (i = 0; i < D.c.length; i++) {
    if (counts[i] && (i === keep || D.c[i].toLowerCase().indexOf(needle) >= 0)) { names.push(i); }
  }
  names.sort(function (x, y) { return D.c[x].toLowerCase() < D.c[y].toLowerCase() ? -1 : 1; });
  var h = '<option value="-1">No cell type</option>';
  for (i = 0; i < names.length; i++) {
    h += '<option value="' + names[i] + '"' + (names[i] === keep ? ' selected' : '') + '>' + esc(D.c[names[i]]) +
      ' (' + counts[names[i]] + ')</option>';
  }
  cellSel.innerHTML = h;
}

var ctl = byId('qc-ctl');
if (ctl && protSel && genSel && cellSel && cellSearch) {
  var ph = '<option value="-1">All protocols</option>', gh = '<option value="-1">Any genome</option>', k;
  for (k = 0; k < D.p.length; k++) { ph += '<option value="' + k + '">' + esc(D.p[k]) + '</option>'; }
  for (k = 0; k < D.g.length; k++) { gh += '<option value="' + k + '">' + esc(D.g[k]) + '</option>'; }
  protSel.innerHTML = ph;
  genSel.innerHTML = gh;
  protSel.value = String(st.p);
  genSel.value = String(st.g);
  protSel.onchange = function () { st.p = parseInt(protSel.value, 10); update(); };
  genSel.onchange = function () { st.g = parseInt(genSel.value, 10); fillCellOptions(); update(); };
  cellSel.onchange = function () {
    var c = parseInt(cellSel.value, 10);
    st.cell = c < 0 ? '' : D.c[c];
    update();
  };
  cellSearch.oninput = function () { fillCellOptions(); };
  fillCellOptions();
  ctl.hidden = false;
}
update();
)JS";
