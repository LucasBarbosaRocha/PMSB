/*
  Demo page for PMSB variant 1. Everything is computed up front by pmsb.js;
  this file turns the run into a list of small events (read a k-mer, add a
  layer, settle a node, follow one edge of the optimal path) and plays them.
*/
(function () {
  'use strict';

  var SVGNS = 'http://www.w3.org/2000/svg';
  var $ = function (id) { return document.getElementById(id); };

  // ---------------------------------------------------------------- i18n
  var PT_STATIC = {
    'back': '← Lucas B. C. Rocha',
    'code': 'Código-fonte',
    'paper': 'Artigo',
    'eyebrow': 'Pesquisa de doutorado · UFMS · demonstração interativa',
    'title': 'Mapeando uma sequência de DNA em um grafo de De Bruijn',
    'lede': 'Dadas uma sequência <code>s</code> e um grafo de De Bruijn <code>G</code>, encontrar o percurso em <code>G</code> cuja sequência induzida seja a mais parecida possível com <code>s</code>. Esta página executa, passo a passo e num exemplo pequeno, o algoritmo exato da tese, portado linha a linha do C++ de <code>variante1/bmt</code>.',
    'h-input': 'Entrada',
    'preset': 'Exemplo',
    'f-reads': 'Leituras que formam o grafo <small>(FASTA ou uma por linha)</small>',
    'f-seq': 'Sequência <code>s</code> a mapear',
    'f-k': 'Tamanho do k-mer <code>k</code>',
    'run': 'Executar ./bmt',
    'play': 'Executar',
    'step': 'Passo',
    'skip': 'Pular etapa',
    'restart': 'Recomeçar',
    'speed': 'Velocidade',
    'st-dbg': 'Grafo de De Bruijn',
    'st-layers': 'Grafo de multicamadas',
    'st-dijkstra': 'Dijkstra',
    'st-trace': 'Caminho mínimo',
    'st-done': 'Resultado',
    'h-dbg': 'Grafo de De Bruijn <code>G</code>',
    'h-term': 'Terminal',
    'h-ml': 'Grafo de multicamadas e Dijkstra',
    'ml-meta': 'uma linha por base de <code>s</code>, uma coluna por vértice do grafo de sequências',
    'lg-dist': 'distância a partir da origem',
    'op-match': 'igual',
    'op-sub': 'substituição',
    'op-ins': 'inserção',
    'op-del': 'remoção',
    'how-sum': 'Como funciona o grafo de multicamadas',
    'how-body': '<p>Cada k-mer de <code>G</code> vira uma cadeia de <code>k</code> vértices, um por base: é o <em>grafo de sequências</em>. O grafo de multicamadas empilha uma cópia dele para cada base de <code>s</code>, mais uma coluna auxiliar para pular bases. Toda aresta custa 0 ou 1:</p><ul><li><b class="t-sub">diagonal para baixo</b>, até um vizinho na camada seguinte: compara a próxima base de <code>s</code> com uma base do grafo (0 se iguais, 1 se diferentes);</li><li><b class="t-del">reta para baixo</b>: descarta uma base de <code>s</code> (custo 1);</li><li><b class="t-ins">para o lado</b>, dentro da camada: usa uma base do grafo sem ler <code>s</code> (custo 1).</li></ul><p>O caminho mais barato da origem ao destino, encontrado com Dijkstra, é um mapeamento ótimo. O método segue Rautiainen e Marschall, <i>Aligning sequences to general graphs in O(V + mE) time</i>.</p>',
    'h-res': 'Alinhamento',
    'cost': 'custo',
    'foot': 'Da tese de doutorado <i>O Problema do Mapeamento de Sequências em Grafos de De Bruijn</i>, Lucas Barbosa Carinhanha Rocha, UFMS/FACOM, 2024, com orientação de Said Sadique Adi e Francisco Eloi Soares de Araujo. Esta página roda só no seu navegador; a implementação de referência é o código C++ do repositório.'
  };

  var TEXT = {
    en: {
      docTitle: 'PMSB · Mapping a sequence to a de Bruijn graph',
      toggle: 'PT', toggleLang: 'pt-BR', toggleLabel: 'Ver em português',
      play: 'Play', pause: 'Pause', replay: 'Replay',
      idle: 'Press <b>Play</b> to watch the exact algorithm run, or <b>Step</b> to go one event at a time.',
      capRead: 'Read {r}, position {p}: k-mer <code>{kmer}</code> {what}.',
      capNew: 'is new, so it becomes a node',
      capOld: 'is already in <code>G</code>',
      capLayer: 'Layer {i}: a copy of the sequence graph for base <code>{c}</code> of <code>s</code>.',
      capSource: 'Dijkstra starts at the source with distance 0.',
      capSink: 'The sink is reached: the optimal cost is <code>{d}</code>.',
      capSettle: 'Settled {where} at distance <code>{d}</code>. {n} of {N} nodes done.',
      whereDummy: 'the skip column of layer {i}',
      whereNode: 'base <code>{b}</code> of k-mer <code>{kmer}</code> in layer {i}',
      capMatch: '<code>s[{i}] = {c}</code> matches base <code>{g}</code> of k-mer <code>{kmer}</code>: cost 0.',
      capSub: '<code>s[{i}] = {c}</code> is replaced by <code>{g}</code> of k-mer <code>{kmer}</code>: cost 1.',
      capIns: 'The walk spends base <code>{g}</code> of k-mer <code>{kmer}</code> that <code>s</code> does not have: insertion, cost 1.',
      capDel: '<code>s[{i}] = {c}</code> has no place in the walk: deletion, cost 1.',
      capDone: 'Optimal cost <code>{cost}</code>: {match} matches, {sub} substitutions, {ins} insertions, {del} deletions.',
      dbgMeta: '{n} k-mers · {e} edges',
      read: 'read {r}',
      stKmers: 'k-mers in G', stSg: 'sequence-graph nodes', stMl: 'multilayer nodes', stEdges: 'multilayer edges',
      stSettled: 'settled by Dijkstra', stQueue: 'in the priority queue',
      alS: 's', alG: 'walk in G',
      walk: 'Walk in <code>G</code>: {walk} ({n} k-mers).',
      tReading: '# reading {n} reads with k = {k}',
      tDbg: '# de Bruijn graph: {n} k-mers, {e} edges; sequence graph: {v} nodes',
      tMl: '# multilayer graph: {m} layers, {N} nodes, {E} edges',
      tDij: '# Dijkstra settled {n} nodes; tracing the path back from the sink',
      errReads: 'Give at least one read with {k} or more bases (A, C, G, T).',
      errSeq: 'The sequence s must have between 1 and {max} bases.',
      errK: 'k must be between 2 and 6.',
      errSize: 'This input is too big for the demo ({N} multilayer nodes, limit {max}). Use fewer or shorter reads.',
      custom: 'Custom (edit the fields)'
    },
    pt: {
      docTitle: 'PMSB · Mapeando uma sequência em um grafo de De Bruijn',
      toggle: 'EN', toggleLang: 'en', toggleLabel: 'View in English',
      play: 'Executar', pause: 'Pausar', replay: 'Repetir',
      idle: 'Aperte <b>Executar</b> para ver o algoritmo exato rodar, ou <b>Passo</b> para avançar um evento por vez.',
      capRead: 'Leitura {r}, posição {p}: o k-mer <code>{kmer}</code> {what}.',
      capNew: 'é novo e vira um vértice',
      capOld: 'já está em <code>G</code>',
      capLayer: 'Camada {i}: uma cópia do grafo de sequências para a base <code>{c}</code> de <code>s</code>.',
      capSource: 'O Dijkstra começa na origem com distância 0.',
      capSink: 'O destino foi alcançado: o custo ótimo é <code>{d}</code>.',
      capSettle: '{where} fechado com distância <code>{d}</code>. {n} de {N} vértices.',
      whereDummy: 'Coluna auxiliar da camada {i}',
      whereNode: 'Base <code>{b}</code> do k-mer <code>{kmer}</code> na camada {i}',
      capMatch: '<code>s[{i}] = {c}</code> casa com a base <code>{g}</code> do k-mer <code>{kmer}</code>: custo 0.',
      capSub: '<code>s[{i}] = {c}</code> é trocada por <code>{g}</code> do k-mer <code>{kmer}</code>: custo 1.',
      capIns: 'O percurso usa a base <code>{g}</code> do k-mer <code>{kmer}</code>, que <code>s</code> não tem: inserção, custo 1.',
      capDel: '<code>s[{i}] = {c}</code> não cabe no percurso: remoção, custo 1.',
      capDone: 'Custo ótimo <code>{cost}</code>: {match} iguais, {sub} substituições, {ins} inserções, {del} remoções.',
      dbgMeta: '{n} k-mers · {e} arestas',
      read: 'leitura {r}',
      stKmers: 'k-mers em G', stSg: 'vértices do grafo de sequências', stMl: 'vértices em multicamadas', stEdges: 'arestas em multicamadas',
      stSettled: 'fechados pelo Dijkstra', stQueue: 'na fila de prioridade',
      alS: 's', alG: 'percurso em G',
      walk: 'Percurso em <code>G</code>: {walk} ({n} k-mers).',
      tReading: '# lendo {n} leituras com k = {k}',
      tDbg: '# grafo de De Bruijn: {n} k-mers, {e} arestas; grafo de sequências: {v} vértices',
      tMl: '# grafo de multicamadas: {m} camadas, {N} vértices, {E} arestas',
      tDij: '# Dijkstra fechou {n} vértices; reconstruindo o caminho a partir do destino',
      errReads: 'Informe ao menos uma leitura com {k} ou mais bases (A, C, G, T).',
      errSeq: 'A sequência s deve ter entre 1 e {max} bases.',
      errK: 'k deve estar entre 2 e 6.',
      errSize: 'Entrada grande demais para a demonstração ({N} vértices em multicamadas, limite {max}). Use menos leituras ou leituras menores.',
      custom: 'Personalizado (edite os campos)'
    }
  };

  var README_READS = '>ref1\nACGTACGTTGCA\n>ref2\nTTGCATGCACGT';
  var PRESETS = [
    { reads: README_READS, s: 'ACGTCCGTTGCA', k: 3, en: 'README example: one substitution', pt: 'Exemplo do README: uma substituição' },
    { reads: README_READS, s: 'ACGTTGCATGCA', k: 3, en: 'Exact walk across both reads', pt: 'Percurso exato pelas duas leituras' },
    { reads: README_READS, s: 'ACGTAACGTTGCA', k: 3, en: 'Extra base in s: deletion', pt: 'Base a mais em s: remoção' },
    { reads: README_READS, s: 'ACGTCGTTGCA', k: 3, en: 'Missing base in s: insertion', pt: 'Base a menos em s: inserção' },
    { reads: README_READS, s: 'GTTGGCATCACG', k: 3, en: 'Insertion and deletion together', pt: 'Inserção e remoção juntas' }
  ];
  var MAX_SEQ = 40;
  var MAX_ML = 12000;

  var lang = 'en';
  var staticNodes = Array.prototype.slice.call(document.querySelectorAll('[data-i18n]'));
  var staticEn = staticNodes.map(function (el) { return el.innerHTML; });

  function esc(x) {
    return String(x).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; });
  }
  // {name} placeholders are escaped; the templates themselves are trusted markup
  function t(key, vars) {
    var s = TEXT[lang][key];
    return s.replace(/\{(\w+)\}/g, function (_, k) { return vars && k in vars ? esc(vars[k]) : ''; });
  }

  // ---------------------------------------------------------------- state
  var R = null;          // result of PMSB.run
  var events = [];
  var idx = 0;
  var playing = false;
  var acc = 0;
  var lastTs = 0;
  var caption = null;    // { key, vars } so it can be re-rendered on language change
  var termLines = [];
  var settledCount = 0;
  var queueSize = 0;
  var SPEEDS = [0.25, 0.5, 0.75, 1, 2, 4, 10];
  var STAGES = ['dbg', 'layers', 'dijkstra', 'trace', 'done'];

  var view = {};         // references to SVG elements of the current run

  // ---------------------------------------------------------------- helpers
  function el(tag, attrs, parent) {
    var e = document.createElementNS(SVGNS, tag);
    if (attrs) for (var a in attrs) e.setAttribute(a, attrs[a]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function cssVar(name) {
    return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  }
  function hexToRgb(h) {
    h = h.replace('#', '');
    if (h.length === 3) h = h.split('').map(function (c) { return c + c; }).join('');
    var n = parseInt(h, 16);
    return [(n >> 16) & 255, (n >> 8) & 255, n & 255];
  }
  function mix(a, b, f) {
    var c = [0, 1, 2].map(function (i) { return Math.round(a[i] + (b[i] - a[i]) * f); });
    return { css: 'rgb(' + c.join(',') + ')', lum: (0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]) / 255 };
  }

  // Fruchterman-Reingold, deterministic so the same input always draws the same graph
  function layoutGraph(n, edges, W, H, nodeW) {
    var pos = [], i, j;
    for (i = 0; i < n; i++) {
      var ang = (2 * Math.PI * i) / Math.max(n, 1);
      pos.push({ x: W / 2 + Math.cos(ang) * W * 0.3 + ((i * 37) % 11) - 5, y: H / 2 + Math.sin(ang) * H * 0.3 + ((i * 53) % 7) - 3 });
    }
    if (n === 1) return [{ x: W / 2, y: H / 2 }];
    var pairs = [], seen = {};
    edges.forEach(function (e) {
      if (e.from === e.to) return;
      var key = Math.min(e.from, e.to) + ':' + Math.max(e.from, e.to);
      if (!seen[key]) { seen[key] = 1; pairs.push([e.from, e.to]); }
    });
    var L = Math.max(nodeW * 1.5, Math.sqrt((W * H) / n) * 0.7);
    var temp = W / 6;
    for (var it = 0; it < 600; it++) {
      var disp = pos.map(function () { return { x: 0, y: 0 }; });
      for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
          var dx = pos[i].x - pos[j].x, dy = (pos[i].y - pos[j].y) * 1.6;
          var d = Math.max(Math.sqrt(dx * dx + dy * dy), 0.5);
          var f = (L * L) / d;
          disp[i].x += (dx / d) * f; disp[i].y += (dy / d) * f;
          disp[j].x -= (dx / d) * f; disp[j].y -= (dy / d) * f;
        }
      }
      pairs.forEach(function (p) {
        var a = pos[p[0]], b = pos[p[1]];
        var dx = a.x - b.x, dy = a.y - b.y;
        var d = Math.max(Math.sqrt(dx * dx + dy * dy), 0.5);
        var f = (d * d) / L;
        disp[p[0]].x -= (dx / d) * f; disp[p[0]].y -= (dy / d) * f;
        disp[p[1]].x += (dx / d) * f; disp[p[1]].y += (dy / d) * f;
      });
      for (i = 0; i < n; i++) {
        disp[i].x += (W / 2 - pos[i].x) * 0.6;
        disp[i].y += (H / 2 - pos[i].y) * 0.9;
        var dl = Math.sqrt(disp[i].x * disp[i].x + disp[i].y * disp[i].y) || 1;
        pos[i].x += (disp[i].x / dl) * Math.min(dl, temp);
        pos[i].y += (disp[i].y / dl) * Math.min(dl, temp);
      }
      temp = Math.max(temp * 0.985, 0.5);
    }
    // fit into the box
    var padX = nodeW / 2 + 12, padY = 34;
    var minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    pos.forEach(function (p) { minX = Math.min(minX, p.x); maxX = Math.max(maxX, p.x); minY = Math.min(minY, p.y); maxY = Math.max(maxY, p.y); });
    var sx = (W - 2 * padX) / Math.max(maxX - minX, 1), sy = (H - 2 * padY) / Math.max(maxY - minY, 1);
    return pos.map(function (p) { return { x: padX + (p.x - minX) * sx, y: padY + (p.y - minY) * sy }; });
  }

  function clipToBox(cx, cy, dx, dy, hw, hh) {
    var s = Math.min(hw / (Math.abs(dx) || 1e-9), hh / (Math.abs(dy) || 1e-9));
    return [cx + dx * s, cy + dy * s];
  }

  // ---------------------------------------------------------------- drawing: de Bruijn graph
  function drawDBG() {
    var svg = $('dbg');
    svg.textContent = '';
    var dbg = R.dbg, n = dbg.kmers.length, k = R.k;
    var nodeW = k * 8.6 + 18, nodeH = 26;
    var W = 640, H = Math.min(460, 250 + n * 9);
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
    var pos = layoutGraph(n, dbg.edges, W, H, nodeW);

    var defs = el('defs', null, svg);
    [['arrow', 'var(--muted)'], ['arrow-walk', 'var(--path)']].forEach(function (m) {
      var mk = el('marker', { id: m[0], viewBox: '0 0 10 10', refX: '9', refY: '5', markerWidth: '7', markerHeight: '7', orient: 'auto-start-reverse', markerUnits: 'userSpaceOnUse' }, defs);
      el('path', { d: 'M0,0 L10,5 L0,10 z', style: 'fill:' + m[1] }, mk);
    });

    var gEdges = el('g', null, svg), gNodes = el('g', null, svg);
    var has = {};
    dbg.edges.forEach(function (e) { has[e.from + ':' + e.to] = true; });
    var edgeEls = {};
    dbg.edges.forEach(function (e) {
      var a = pos[e.from], b = pos[e.to], d;
      if (e.from === e.to) {
        d = 'M' + (a.x - 8) + ',' + (a.y - nodeH / 2) + ' C' + (a.x - 22) + ',' + (a.y - nodeH / 2 - 30) + ' ' + (a.x + 22) + ',' + (a.y - nodeH / 2 - 30) + ' ' + (a.x + 8) + ',' + (a.y - nodeH / 2 - 1);
      } else {
        var mx = (a.x + b.x) / 2, my = (a.y + b.y) / 2;
        var dx = b.x - a.x, dy = b.y - a.y, len = Math.sqrt(dx * dx + dy * dy) || 1;
        var off = has[e.to + ':' + e.from] ? 16 : 0;
        var cx = mx - (dy / len) * off, cy = my + (dx / len) * off;
        var s = clipToBox(a.x, a.y, cx - a.x, cy - a.y, nodeW / 2 + 1, nodeH / 2 + 1);
        var t2 = clipToBox(b.x, b.y, cx - b.x, cy - b.y, nodeW / 2 + 3, nodeH / 2 + 3);
        d = 'M' + s[0].toFixed(1) + ',' + s[1].toFixed(1) + ' Q' + cx.toFixed(1) + ',' + cy.toFixed(1) + ' ' + t2[0].toFixed(1) + ',' + t2[1].toFixed(1);
      }
      var p = el('path', { d: d, 'class': 'edge hidden', 'marker-end': 'url(#arrow)' }, gEdges);
      edgeEls[e.from + ':' + e.to] = p;
    });

    var nodeEls = dbg.kmers.map(function (kmer, q) {
      var g = el('g', { 'class': 'node hidden', transform: 'translate(' + pos[q].x.toFixed(1) + ',' + pos[q].y.toFixed(1) + ')' }, gNodes);
      el('rect', { x: -nodeW / 2, y: -nodeH / 2, width: nodeW, height: nodeH, rx: 6 }, g);
      var tx = el('text', null, g); tx.textContent = kmer;
      var ord = el('text', { 'class': 'order', y: nodeH / 2 + 11, 'text-anchor': 'middle' }, g);
      return { g: g, ord: ord, orders: [] };
    });
    view.dbg = { edgeEls: edgeEls, nodeEls: nodeEls, shown: new Array(n).fill(false), flash: -1, current: -1 };
    $('dbg-meta').innerHTML = t('dbgMeta', { n: n, e: dbg.edges.length });
  }

  function drawReads() {
    var box = $('reads-view');
    box.textContent = '';
    view.reads = R.reads.map(function (read, r) {
      var line = document.createElement('div');
      line.className = 'read';
      var lab = document.createElement('span');
      lab.className = 'lbl';
      lab.dataset.r = r + 1;
      lab.textContent = TEXT[lang].read.replace('{r}', r + 1);
      line.appendChild(lab);
      var chars = read.split('').map(function (c) {
        var b = document.createElement('b'); b.textContent = c; line.appendChild(b); return b;
      });
      box.appendChild(line);
      return chars;
    });
  }

  // ---------------------------------------------------------------- drawing: multilayer grid
  function drawML() {
    var svg = $('ml');
    svg.textContent = '';
    var V = R.sg.V, m = R.s.length, k = R.k;
    var avail = Math.max($('ml-wrap').clientWidth, 320);
    var c = Math.max(12, Math.min(26, Math.floor((avail - 60) / (V + 1))));
    var left = 46, top = 66, endH = 26;
    var W = left + (V + 1) * c + 8, H = top + endH + m * c + endH + 4;
    svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
    svg.setAttribute('width', W);
    svg.setAttribute('height', H);
    var colX = function (col) { return left + (col + 1) * c; }; // col -1 = dummy
    var rowY = function (layer) { return top + endH + (layer - 1) * c; };

    // header: dummy column, k-mer groups and their bases
    var head = el('g', null, svg);
    var dl = el('text', { 'class': 'head-base', x: colX(-1) + c / 2, y: top - 6 }, head); dl.textContent = '∅';
    var kmerLabels = R.dbg.kmers.map(function (kmer, q) {
      var x0 = colX(q * k), x1 = colX(q * k + k - 1) + c;
      el('path', { 'class': 'bracket', d: 'M' + (x0 + 2) + ',' + (top - 26) + ' V' + (top - 22) + ' H' + (x1 - 2) + ' V' + (top - 26) }, head);
      var lab = el('text', { 'class': 'head-kmer', x: (x0 + x1) / 2, y: top - 30 }, head);
      lab.textContent = c * k >= 30 ? kmer : '';
      for (var i = 0; i < k; i++) {
        var tb = el('text', { 'class': 'head-base', x: colX(q * k + i) + c / 2, y: top - 6 }, head);
        tb.textContent = kmer.charAt(i);
      }
      return lab;
    });
    if (c * k < 30) {
      // labels would collide: show the k-mer only every few groups
      var every = Math.ceil(30 / (c * k));
      kmerLabels.forEach(function (lab, q) { if (q % every === 0) lab.textContent = R.dbg.kmers[q]; });
    }

    // dummy column band
    el('rect', { 'class': 'dummy-col', x: colX(-1), y: rowY(1), width: c, height: m * c }, svg);

    // source and sink
    var midX = left + ((V + 1) * c) / 2;
    var src = el('g', { 'class': 'endpoint' }, svg);
    el('circle', { cx: midX, cy: top + endH / 2 - 2, r: 9 }, src);
    var st = el('text', { x: midX, y: top + endH / 2 - 2 }, src); st.textContent = 's';
    var snk = el('g', { 'class': 'endpoint' }, svg);
    var sinkY = rowY(m) + c + endH / 2 + 2;
    el('circle', { cx: midX, cy: sinkY, r: 9 }, snk);
    var tt = el('text', { x: midX, y: sinkY }, snk); tt.textContent = 't';

    var cells = new Array(R.ml.N);
    var rows = [], rowLabels = [];
    for (var layer = 1; layer <= m; layer++) {
      var g = el('g', { 'class': 'row row-hidden' }, svg);
      var y = rowY(layer);
      var ri = el('text', { 'class': 'row-idx', x: 14, y: y + c / 2 }, g); ri.textContent = layer;
      var rl = el('text', { 'class': 'row-label', x: 28, y: y + c / 2 }, g); rl.textContent = R.s.charAt(layer - 1);
      rowLabels.push(rl);
      for (var col = -1; col < V; col++) {
        var id = 1 + (layer - 1) * (V + 1) + (col + 1);
        cells[id] = el('rect', { 'class': 'cell', x: colX(col) + 0.5, y: y + 0.5, width: c - 1, height: c - 1, rx: 2 }, g);
      }
      rows.push(g);
    }
    var gText = el('g', null, svg);
    var latest = el('rect', { 'class': 'latest', width: c, height: c, rx: 3, visibility: 'hidden' }, svg);
    var pathLine = el('polyline', { 'class': 'path-line', points: '' }, svg);
    var gDots = el('g', null, svg);

    var center = function (id) {
      if (id === R.ml.source) return [midX, top + endH / 2 - 2];
      if (id === R.ml.sink) return [midX, sinkY];
      var p = R.ml.layerOf(id);
      return [colX(p.col) + c / 2, rowY(p.layer) + c / 2];
    };

    var maxD = 0;
    R.dj.order.forEach(function (o) { if (o[0] !== R.ml.sink && isFinite(o[1])) maxD = Math.max(maxD, o[1]); });

    view.ml = {
      c: c, cells: cells, rows: rows, rowLabels: rowLabels, kmerLabels: kmerLabels, gText: gText, latest: latest,
      pathLine: pathLine, gDots: gDots, pathPts: [], src: src, snk: snk, center: center, maxD: maxD,
      settled: [], curRow: -1
    };
  }

  function colorCell(id, d) {
    var v = view.ml;
    var f = v.maxD ? d / v.maxD : 0;
    var col = mix(hexToRgb(cssVar('--ramp-0')), hexToRgb(cssVar('--ramp-1')), f);
    var rect = v.cells[id];
    rect.style.fill = col.css;
    rect.style.stroke = 'transparent';
    return col;
  }

  function recolor() {
    if (!view.ml) return;
    view.ml.settled.forEach(function (s) {
      var col = colorCell(s.id, s.d);
      if (s.txt) s.txt.style.fill = col.lum > 0.55 ? '#1d211e' : '#ffffff';
    });
  }

  // ---------------------------------------------------------------- terminal, stats, caption
  function renderTerminal() {
    var html = termLines.map(function (l) {
      var text = l.key ? t(l.key, l.vars) : esc(l.text);
      if (l.cls === 'cmd') return '<span class="prompt">$</span> ' + text;
      return '<span class="' + l.cls + '">' + text + '</span>';
    }).join('\n');
    var term = $('terminal');
    term.innerHTML = html + (html ? '\n' : '') + '<span class="prompt">$</span> <span class="cursor"></span>';
    term.scrollTop = term.scrollHeight;
  }
  function term(line) { termLines.push(line); renderTerminal(); }

  function renderStats() {
    var T = TEXT[lang];
    var items = [
      [T.stKmers, R.dbg.kmers.length], [T.stSg, R.sg.V],
      [T.stMl, R.ml.N], [T.stEdges, R.ml.edgeCount],
      [T.stSettled, settledCount + ' / ' + R.dj.order.length], [T.stQueue, queueSize]
    ];
    $('stats').innerHTML = items.map(function (it) {
      return '<div><dt>' + esc(it[0]) + '</dt><dd>' + esc(it[1]) + '</dd></div>';
    }).join('');
  }

  function setCaption(key, vars) {
    caption = { key: key, vars: vars };
    $('caption').innerHTML = t(key, vars);
  }

  function setStage(stage) {
    var at = STAGES.indexOf(stage);
    Array.prototype.forEach.call($('stages').children, function (li, i) {
      li.classList.toggle('active', i === at);
      li.classList.toggle('done', i < at);
    });
  }

  // ---------------------------------------------------------------- events
  function nodeDesc(col) {
    return { kmer: R.dbg.kmers[R.sg.kmerOf[col]], b: R.sg.base[col] };
  }

  function buildEvents() {
    var ev = [];
    var dbg = R.dbg, ml = R.ml, sg = R.sg;

    // 1. de Bruijn graph, one k-mer at a time
    dbg.steps.forEach(function (st, i) {
      ev.push({
        stage: 'dbg',
        run: function () {
          var D = view.dbg;
          if (i === 0) term({ cls: 'dim', key: 'tReading', vars: { n: R.reads.length, k: R.k } });
          view.reads.forEach(function (chars) { chars.forEach(function (b) { b.classList.remove('win'); }); });
          for (var p = st.pos; p < st.pos + R.k; p++) view.reads[st.read][p].classList.add('win');
          if (D.flash >= 0) D.nodeEls[D.flash].g.classList.remove('flash');
          var node = D.nodeEls[st.id];
          if (!D.shown[st.id]) {
            D.shown[st.id] = true;
            node.g.classList.remove('hidden');
            node.g.classList.add('appear');
            dbg.edges.forEach(function (e) {
              if (D.shown[e.from] && D.shown[e.to]) D.edgeEls[e.from + ':' + e.to].classList.remove('hidden');
            });
          }
          node.g.classList.add('flash');
          D.flash = st.id;
          caption = { custom: function () {
            return t('capRead', { r: st.read + 1, p: st.pos + 1, kmer: st.kmer }).replace('{what}', '')
              .replace(/\s*\.$/, ' ' + TEXT[lang][st.isNew ? 'capNew' : 'capOld'] + '.');
          } };
          $('caption').innerHTML = caption.custom();
        }
      });
    });

    // 2. multilayer graph, one layer at a time
    for (var layer = 1; layer <= R.s.length; layer++) {
      (function (layer) {
        ev.push({
          stage: 'layers',
          run: function () {
            if (layer === 1) {
              var D = view.dbg;
              if (D.flash >= 0) D.nodeEls[D.flash].g.classList.remove('flash');
              view.reads.forEach(function (chars) { chars.forEach(function (b) { b.classList.remove('win'); }); });
              term({ cls: 'dim', key: 'tDbg', vars: { n: dbg.kmers.length, e: dbg.edges.length, v: sg.V } });
              term({ cls: 'out', text: 'Comprimento: ' + R.s.length });
            }
            var row = view.ml.rows[layer - 1];
            row.classList.remove('row-hidden');
            row.classList.add('row-in');
            if (layer === R.s.length) term({ cls: 'dim', key: 'tMl', vars: { m: R.s.length, N: ml.N, E: ml.edgeCount } });
            setCaption('capLayer', { i: layer, c: R.s.charAt(layer - 1) });
          }
        });
      })(layer);
    }

    // 3. Dijkstra, one settled node per event
    R.dj.order.forEach(function (o, i) {
      ev.push({
        stage: 'dijkstra',
        run: function () {
          var id = o[0], d = o[1], v = view.ml;
          settledCount = i + 1;
          queueSize = o[2];
          if (id === ml.source) {
            v.src.classList.add('done');
            setCaption('capSource', {});
          } else if (id === ml.sink) {
            v.snk.classList.add('done');
            setCaption('capSink', { d: d });
          } else {
            var col = colorCell(id, d), rect = v.cells[id];
            var x = +rect.getAttribute('x') - 0.5, y = +rect.getAttribute('y') - 0.5;
            var rec = { id: id, d: d, txt: null };
            if (v.c >= 15) {
              var txt = el('text', { 'class': 'dist', x: x + v.c / 2, y: y + v.c / 2 + 0.5 }, v.gText);
              txt.textContent = d;
              txt.style.fill = col.lum > 0.55 ? '#1d211e' : '#ffffff';
              rec.txt = txt;
            }
            v.settled.push(rec);
            v.latest.setAttribute('x', x);
            v.latest.setAttribute('y', y);
            v.latest.setAttribute('visibility', 'visible');
            var p = ml.layerOf(id);
            if (v.curRow >= 0) v.rowLabels[v.curRow].classList.remove('cur');
            v.curRow = p.layer - 1;
            v.rowLabels[v.curRow].classList.add('cur');
            caption = { custom: function () {
              var w = p.col < 0 ? t('whereDummy', { i: p.layer }) : t('whereNode', { i: p.layer, b: nodeDesc(p.col).b, kmer: nodeDesc(p.col).kmer });
              return TEXT[lang].capSettle.replace('{where}', w).replace('{d}', d).replace('{n}', settledCount).replace('{N}', R.dj.order.length);
            } };
            $('caption').innerHTML = caption.custom();
          }
          renderStats();
        }
      });
    });

    // 4. traceback, one alignment column per event
    var walkOrder = 0, lastKmer = -1;
    var ops = R.result.ops;
    ev.push({
      stage: 'trace',
      run: function () {
        var v = view.ml;
        v.latest.setAttribute('visibility', 'hidden');
        if (v.curRow >= 0) v.rowLabels[v.curRow].classList.remove('cur');
        term({ cls: 'dim', key: 'tDij', vars: { n: R.dj.order.length } });
        v.pathPts = [v.center(ml.source)];
        v.pathLine.setAttribute('points', v.pathPts.map(function (p) { return p.join(','); }).join(' '));
        $('align').textContent = '';
        addAlignLabels();
        setCaption('capSource', {});
      }
    });
    ops.forEach(function (o, i) {
      ev.push({
        stage: 'trace',
        run: function () {
          var v = view.ml, D = view.dbg;
          var ctr = v.center(o.ml);
          v.pathPts.push(ctr);
          v.pathLine.setAttribute('points', v.pathPts.map(function (p) { return p.join(','); }).join(' '));
          el('circle', { 'class': 'path-dot', cx: ctr[0], cy: ctr[1], r: Math.max(3, v.c * 0.26), style: 'fill:var(--' + o.op + ')' }, v.gDots);
          var kmer = '';
          if (o.node >= 0) {
            var q = R.sg.kmerOf[o.node];
            kmer = R.dbg.kmers[q];
            if (q !== lastKmer) {
              walkOrder++;
              if (lastKmer >= 0) {
                D.nodeEls[lastKmer].g.classList.remove('current');
                var edge = D.edgeEls[lastKmer + ':' + q];
                if (edge) { edge.classList.add('walk'); edge.setAttribute('marker-end', 'url(#arrow-walk)'); }
              }
              var ne = D.nodeEls[q];
              ne.g.classList.add('walk', 'current');
              ne.orders.push(walkOrder);
              ne.ord.textContent = ne.orders.join(', ');
              v.kmerLabels[q].classList.add('walk');
              if (!v.kmerLabels[q].textContent) v.kmerLabels[q].textContent = kmer;
              lastKmer = q;
            }
          }
          addAlignColumn(o);
          var key = { match: 'capMatch', sub: 'capSub', ins: 'capIns', del: 'capDel' }[o.op];
          setCaption(key, { i: o.layer, c: o.s, g: o.g, kmer: kmer });
        }
      });
    });

    // 5. result
    ev.push({
      stage: 'done',
      run: function () {
        var v = view.ml, D = view.dbg;
        if (lastKmer >= 0) D.nodeEls[lastKmer].g.classList.remove('current');
        v.pathPts.push(v.center(ml.sink));
        v.pathLine.setAttribute('points', v.pathPts.map(function (p) { return p.join(','); }).join(' '));
        term({ cls: 'out', text: 'Sequência mapeada (com as alterações aplicadas): ' + R.result.mapped });
        term({ cls: 'hl', text: 'Custo: ' + R.cost });
        $('cost-val').textContent = R.cost;
        $('cost').hidden = false;
        renderWalk();
        var c = R.result.count;
        setCaption('capDone', { cost: R.cost, match: c.match, sub: c.sub, ins: c.ins, del: c.del });
      }
    });
    return ev;
  }

  // ---------------------------------------------------------------- alignment
  var MARK = { match: '|', sub: '×', ins: '+', del: '−' };
  function addAlignLabels() {
    var box = $('align');
    ['alS', '', 'alG'].forEach(function (key) {
      var d = document.createElement('div');
      d.className = 'lab';
      if (key) { d.dataset.key = key; d.textContent = TEXT[lang][key]; }
      box.appendChild(d);
    });
  }
  function addAlignColumn(o) {
    var box = $('align');
    var top = document.createElement('div'), mid = document.createElement('div'), bot = document.createElement('div');
    top.className = 'c new op-' + o.op + (o.s === '-' ? ' gap' : '');
    mid.className = 'c mark new op-' + o.op;
    bot.className = 'c g new op-' + o.op + (o.g === '-' ? ' gap' : '');
    top.textContent = o.s;
    mid.textContent = MARK[o.op];
    bot.textContent = o.g;
    box.appendChild(top); box.appendChild(mid); box.appendChild(bot);
    box.parentNode.scrollLeft = box.parentNode.scrollWidth;
  }
  function renderWalk() {
    var w = R.result.walk.map(function (q) { return R.dbg.kmers[q]; });
    if (!w.length) { $('walk').innerHTML = ''; return; }
    $('walk').innerHTML = TEXT[lang].walk
      .replace('{walk}', w.map(function (x) { return '<code>' + esc(x) + '</code>'; }).join(' → '))
      .replace('{n}', w.length);
  }

  // ---------------------------------------------------------------- player
  function rate(stage) {
    var base = { dbg: 2.5, layers: 10, dijkstra: Math.max(35, R.dj.order.length / 12), trace: 3, done: 1 }[stage];
    return base * SPEEDS[+$('speed').value];
  }

  function applyNext() {
    if (idx >= events.length) return false;
    var e = events[idx++];
    if (!view.stage || view.stage !== e.stage) { view.stage = e.stage; setStage(e.stage); }
    e.run();
    if (idx >= events.length) {
      setStage('done');
      Array.prototype.forEach.call($('stages').children, function (li) { li.classList.add('done'); li.classList.remove('active'); });
      pause();
      updateButtons();
    }
    return true;
  }

  function frame(ts) {
    if (!playing) return;
    var dt = lastTs ? Math.min((ts - lastTs) / 1000, 0.1) : 0;
    lastTs = ts;
    if (idx < events.length) acc += dt * rate(events[idx].stage);
    var budget = 400;
    while (acc >= 1 && idx < events.length && budget-- > 0) {
      var before = events[idx].stage;
      applyNext();
      acc -= 1;
      if (idx < events.length && events[idx].stage !== before) { acc = 0; break; }
    }
    if (playing) requestAnimationFrame(frame);
  }

  function play() {
    if (idx >= events.length) restart();
    playing = true;
    lastTs = 0;
    acc = 1; // first event right away
    updateButtons();
    requestAnimationFrame(frame);
  }
  function pause() { playing = false; updateButtons(); }

  function updateButtons() {
    var T = TEXT[lang];
    $('play').textContent = playing ? T.pause : (idx >= events.length && events.length ? T.replay : T.play);
    var end = idx >= events.length;
    $('step').disabled = end;
    $('skip').disabled = end;
  }

  function skipStage() {
    if (idx >= events.length) return;
    var stage = events[idx].stage;
    while (idx < events.length && events[idx].stage === stage) applyNext();
  }

  // ---------------------------------------------------------------- setup
  function setup() {
    events = [];
    idx = 0; acc = 0; settledCount = 0; queueSize = 0;
    view = {};
    termLines = [];
    $('cost').hidden = true;
    $('align').textContent = '';
    $('walk').textContent = '';
    drawReads();
    drawDBG();
    drawML();
    events = buildEvents();
    term({ cls: 'cmd', text: './bin/bmt -s sequence.fasta -g grafo.fasta -k ' + R.k + ' -t 0 -p 0' });
    renderStats();
    setStage(null);
    setCaption('idle', {});
    updateButtons();
  }

  function restart() {
    pause();
    setup();
  }

  function readInputs() {
    var reads = $('reads').value, s = PMSB.cleanSequence($('seq').value), k = parseInt($('k').value, 10);
    if (!(k >= 2 && k <= 6)) return { error: t('errK') };
    var parsed = PMSB.parseReads(reads).filter(function (r) { return r.length >= k && r.indexOf('N') === -1; });
    if (!parsed.length) return { error: t('errReads', { k: k }) };
    if (s.length < 1 || s.length > MAX_SEQ || s.indexOf('N') !== -1) return { error: t('errSeq', { max: MAX_SEQ }) };
    var kmers = new Set();
    parsed.forEach(function (r) { for (var i = 0; i + k <= r.length; i++) kmers.add(r.substr(i, k)); });
    var N = s.length * (kmers.size * k + 1) + 2;
    if (N > MAX_ML) return { error: t('errSize', { N: N, max: MAX_ML }) };
    return { reads: reads, s: s, k: k };
  }

  function runFromInputs(autoplay) {
    var inp = readInputs();
    var err = $('error');
    if (inp.error) { err.innerHTML = inp.error; err.hidden = false; return; }
    err.hidden = true;
    pause();
    R = PMSB.run(inp.reads, inp.s, inp.k);
    setup();
    if (autoplay) play();
  }

  function fillPresets() {
    var sel = $('preset'), cur = sel.value;
    sel.textContent = '';
    PRESETS.forEach(function (p, i) {
      var o = document.createElement('option'); o.value = String(i); o.textContent = p[lang]; sel.appendChild(o);
    });
    var o = document.createElement('option'); o.value = 'custom'; o.textContent = TEXT[lang].custom; sel.appendChild(o);
    sel.value = cur || '0';
  }

  function loadPreset(i) {
    var p = PRESETS[i];
    $('reads').value = p.reads;
    $('seq').value = p.s;
    $('k').value = p.k;
  }

  // ---------------------------------------------------------------- language
  function applyLang(next) {
    lang = next;
    var T = TEXT[lang];
    staticNodes.forEach(function (node, i) {
      var key = node.getAttribute('data-i18n');
      node.innerHTML = lang === 'pt' && PT_STATIC[key] ? PT_STATIC[key] : staticEn[i];
    });
    document.documentElement.lang = lang === 'pt' ? 'pt-BR' : 'en';
    document.title = T.docTitle;
    var btn = $('lang-toggle');
    btn.textContent = T.toggle;
    btn.setAttribute('lang', T.toggleLang);
    btn.setAttribute('aria-label', T.toggleLabel);
    fillPresets();
    if (R) {
      renderTerminal();
      renderStats();
      $('dbg-meta').innerHTML = t('dbgMeta', { n: R.dbg.kmers.length, e: R.dbg.edges.length });
      document.querySelectorAll('#reads-view .lbl').forEach(function (l) { l.textContent = T.read.replace('{r}', l.dataset.r); });
      document.querySelectorAll('#align .lab').forEach(function (l) { if (l.dataset.key) l.textContent = T[l.dataset.key]; });
      if (!$('cost').hidden) renderWalk();
      if (caption) $('caption').innerHTML = caption.custom ? caption.custom() : t(caption.key, caption.vars);
    }
    updateButtons();
    try { history.replaceState(null, '', lang === 'pt' ? '?lang=pt' : location.pathname); } catch (e) { /* file:// */ }
  }

  // ---------------------------------------------------------------- wiring
  $('lang-toggle').addEventListener('click', function () { applyLang(lang === 'en' ? 'pt' : 'en'); });
  $('preset').addEventListener('change', function () {
    if (this.value === 'custom') return;
    loadPreset(+this.value);
    runFromInputs(true);
  });
  ['reads', 'seq', 'k'].forEach(function (id) {
    $(id).addEventListener('input', function () { $('preset').value = 'custom'; });
  });
  $('seq').addEventListener('keydown', function (e) { if (e.key === 'Enter') runFromInputs(true); });
  $('run').addEventListener('click', function () { runFromInputs(true); });
  $('play').addEventListener('click', function () { if (playing) pause(); else play(); });
  $('step').addEventListener('click', function () { pause(); applyNext(); updateButtons(); });
  $('skip').addEventListener('click', function () { skipStage(); updateButtons(); });
  $('restart').addEventListener('click', function () { restart(); });
  $('speed').addEventListener('input', function () { $('speed-out').textContent = SPEEDS[+this.value] + '×'; });
  if (window.matchMedia) {
    window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', recolor);
  }

  var params = new URLSearchParams(location.search);
  var startLang = params.get('lang') === 'pt' || (!params.get('lang') && /^pt/i.test(navigator.language || '')) ? 'pt' : 'en';
  applyLang(startLang);
  loadPreset(0);
  $('preset').value = '0';
  runFromInputs(false);
  var reduce = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  if (!reduce) setTimeout(play, 700);
})();
