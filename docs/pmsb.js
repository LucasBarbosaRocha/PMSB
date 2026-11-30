/*
  PMSB, variant 1: exact algorithm (BSMT) ported to JavaScript for the demo page.

  Mirrors variante1/bmt/bmt.cpp with the traditional sequence graph (-t 0):
    1. de Bruijn graph: every distinct k-mer of the reads (utils/myDBGgraph.cpp).
    2. Traditional sequence graph: each k-mer becomes a chain of k one-base
       nodes; the first node of each chain is a start node; the last node of
       k-mer X points to the last node of k-mer Y when Y = X[1..] + b.
    3. Multilayer graph (Rautiainen & Marschall), one layer per base of s,
       each layer = 1 dummy node + one copy of every sequence-graph node
       (utils/marschall.cpp, buildMultilayerGraph).
    4. Dijkstra from the source to the sink; the cost is the optimal number of
       edits (substitution, insertion and deletion cost 1 each).

  Runs in the browser (window.PMSB) and in Node (module.exports) so the
  result can be checked against the C++ binary.
*/
(function (root) {
  'use strict';

  var BASES = ['A', 'C', 'G', 'T'];

  function cleanSequence(text) {
    return String(text || '').toUpperCase().replace(/[^ACGTN]/g, '');
  }

  // Accepts FASTA (">name" lines followed by a sequence) or one sequence per line.
  function parseReads(text) {
    var reads = [];
    String(text || '').split(/\r?\n/).forEach(function (line) {
      line = line.trim();
      if (!line || line.charAt(0) === '>') return;
      var seq = cleanSequence(line);
      if (seq) reads.push(seq);
    });
    return reads;
  }

  function buildDeBruijn(reads, k) {
    var index = new Map(); // k-mer -> position in kmers
    var kmers = [];
    var steps = []; // order in which k-mers were read, for the animation
    reads.forEach(function (read, r) {
      if (read.indexOf('N') !== -1) return; // same as Hash::insertSequence
      for (var i = 0; i + k <= read.length; i++) {
        var kmer = read.substr(i, k);
        var isNew = !index.has(kmer);
        if (isNew) {
          index.set(kmer, kmers.length);
          kmers.push(kmer);
        }
        steps.push({ read: r, pos: i, kmer: kmer, id: index.get(kmer), isNew: isNew });
      }
    });
    var edges = [];
    kmers.forEach(function (kmer, from) {
      BASES.forEach(function (b) {
        var next = kmer.substr(1) + b;
        if (index.has(next)) edges.push({ from: from, to: index.get(next), base: b });
      });
    });
    return { k: k, kmers: kmers, index: index, edges: edges, steps: steps };
  }

  function buildSequenceGraph(dbg) {
    var k = dbg.k;
    var V = dbg.kmers.length * k;
    var base = new Array(V);
    var kmerOf = new Array(V);
    var offset = new Array(V);
    var start = new Array(V).fill(false);
    var adj = [];
    for (var v = 0; v < V; v++) adj.push([]);

    dbg.kmers.forEach(function (kmer, q) {
      for (var i = 0; i < k; i++) {
        var v = q * k + i;
        base[v] = kmer.charAt(i);
        kmerOf[v] = q;
        offset[v] = i;
        if (i === 0) start[v] = true;
        if (i < k - 1) adj[v].push(v + 1);
      }
    });
    dbg.edges.forEach(function (e) {
      // SequenceGraph::insertEdge drops self-loops (a k-mer like AAA) and repeated edges
      var u = e.from * k + k - 1, v = e.to * k + k - 1;
      if (u !== v && adj[u].indexOf(v) === -1) adj[u].push(v);
    });
    return { V: V, k: k, base: base, kmerOf: kmerOf, offset: offset, start: start, adj: adj };
  }

  // Multilayer graph. Node ids:
  //   0                       source "s"
  //   1 + (i-1)(V+1)          dummy of layer i (i = 1..m)
  //   1 + (i-1)(V+1) + 1 + j  copy of sequence-graph node j in layer i
  //   1 + m(V+1)              sink "t"
  function buildMultilayer(sg, s) {
    var V = sg.V;
    var m = s.length;
    var N = m * (V + 1) + 2;
    var adj = [];
    for (var u = 0; u < N; u++) adj.push([]);
    var dummy = function (i) { return 1 + (i - 1) * (V + 1); };
    var node = function (i, j) { return dummy(i) + 1 + j; };
    var w = function (j, i) { return sg.base[j] === s.charAt(i - 1) ? 0 : 1; };
    var edgeCount = 0;
    // same rule as SequenceGraph::insertEdge: no self-loops, and the first edge u->v wins
    var add = function (u, v, cost, type) {
      if (u === v) return;
      for (var e = 0; e < adj[u].length; e++) if (adj[u][e].to === v) return;
      adj[u].push({ to: v, cost: cost, type: type });
      edgeCount++;
    };

    for (var i = 1; i <= m; i++) {
      // insertion: walk inside the layer, spending a graph base without reading s
      for (var j = 0; j < V; j++) {
        sg.adj[j].forEach(function (a) { add(node(i, j), node(i, a), 1, 'ins'); });
      }
      var prevDummy = i === 1 ? 0 : dummy(i - 1);
      add(prevDummy, dummy(i), 1, 'del');
      for (j = 0; j < V; j++) {
        if (sg.start[j]) add(prevDummy, node(i, j), w(j, i), 'sub');
      }
      if (i > 1) {
        for (j = 0; j < V; j++) {
          // deletion first, exactly like marschall.cpp: it wins over a parallel substitution
          add(node(i - 1, j), node(i, j), 1, 'del');
          for (var a = 0; a < sg.adj[j].length; a++) {
            var to = sg.adj[j][a];
            add(node(i - 1, j), node(i, to), w(to, i), 'sub');
          }
        }
      }
    }
    var sink = 1 + m * (V + 1);
    add(dummy(m), sink, 0, 'end');
    for (j = 0; j < V; j++) add(node(m, j), sink, 0, 'end');

    // where each multilayer node sits on the (layer, column) grid; column -1 = dummy
    var layerOf = function (u) {
      if (u === 0) return { layer: 0, col: -1 };
      if (u === sink) return { layer: m + 1, col: -1 };
      var r = u - 1;
      return { layer: Math.floor(r / (V + 1)) + 1, col: (r % (V + 1)) - 1 };
    };
    return { N: N, V: V, m: m, adj: adj, source: 0, sink: sink, edgeCount: edgeCount, layerOf: layerOf };
  }

  // Binary heap keyed by [dist, node], the same order as std::priority_queue with greater<>.
  function Heap() { this.a = []; }
  Heap.prototype.less = function (x, y) { return x[0] < y[0] || (x[0] === y[0] && x[1] < y[1]); };
  Heap.prototype.push = function (item) {
    var a = this.a; a.push(item);
    var i = a.length - 1;
    while (i > 0) {
      var p = (i - 1) >> 1;
      if (!this.less(a[i], a[p])) break;
      var t = a[i]; a[i] = a[p]; a[p] = t; i = p;
    }
  };
  Heap.prototype.pop = function () {
    var a = this.a, top = a[0], last = a.pop();
    if (a.length) {
      a[0] = last;
      var i = 0;
      for (;;) {
        var l = 2 * i + 1, r = l + 1, s = i;
        if (l < a.length && this.less(a[l], a[s])) s = l;
        if (r < a.length && this.less(a[r], a[s])) s = r;
        if (s === i) break;
        var t = a[i]; a[i] = a[s]; a[s] = t; i = s;
      }
    }
    return top;
  };
  Object.defineProperty(Heap.prototype, 'size', { get: function () { return this.a.length; } });

  function dijkstra(ml) {
    var dist = new Array(ml.N).fill(Infinity);
    var prev = new Array(ml.N).fill(-1);
    var prevType = new Array(ml.N).fill(null);
    var done = new Array(ml.N).fill(false);
    var order = []; // settle order, for the animation: [node, dist, queueSize]
    var pq = new Heap();
    dist[ml.source] = 0;
    pq.push([0, ml.source]);
    while (pq.size) {
      var top = pq.pop(), u = top[1];
      if (done[u]) continue;
      done[u] = true;
      order.push([u, dist[u], pq.size]);
      var edges = ml.adj[u];
      for (var e = 0; e < edges.length; e++) {
        var ed = edges[e], nd = dist[u] + ed.cost;
        if (nd < dist[ed.to]) {
          dist[ed.to] = nd;
          prev[ed.to] = u;
          prevType[ed.to] = ed.type;
          pq.push([nd, ed.to]);
        }
      }
    }
    return { dist: dist, prev: prev, prevType: prevType, order: order };
  }

  // Turns the shortest path into an alignment between s and the walk in the graph.
  function traceback(sg, ml, s, dj) {
    var path = [];
    for (var v = ml.sink; v !== -1; v = dj.prev[v]) path.push(v);
    path.reverse();
    var ops = [];
    for (var p = 1; p < path.length; p++) {
      var to = path[p], type = dj.prevType[to];
      if (type === 'end') break;
      var pos = ml.layerOf(to);
      var j = pos.col;
      if (type === 'sub') {
        var g = sg.base[j], c = s.charAt(pos.layer - 1);
        ops.push({ op: g === c ? 'match' : 'sub', s: c, g: g, node: j, layer: pos.layer, ml: to });
      } else if (type === 'del') {
        ops.push({ op: 'del', s: s.charAt(pos.layer - 1), g: '-', node: j, layer: pos.layer, ml: to });
      } else if (type === 'ins') {
        ops.push({ op: 'ins', s: '-', g: sg.base[j], node: j, layer: pos.layer, ml: to });
      }
    }
    // the k-mers of the de Bruijn graph that the walk goes through, in order
    var walk = [];
    ops.forEach(function (o) {
      if (o.node < 0) return;
      var q = sg.kmerOf[o.node];
      if (walk[walk.length - 1] !== q) walk.push(q);
    });
    var mapped = ops.map(function (o) { return o.op === 'del' ? '-' : o.g; }).join('');
    var count = { match: 0, sub: 0, ins: 0, del: 0 };
    ops.forEach(function (o) { count[o.op]++; });
    return { path: path, ops: ops, walk: walk, mapped: mapped, count: count };
  }

  function run(readsText, s, k) {
    var reads = parseReads(readsText);
    s = cleanSequence(s);
    var dbg = buildDeBruijn(reads, k);
    var sg = buildSequenceGraph(dbg);
    var ml = buildMultilayer(sg, s);
    var dj = dijkstra(ml);
    var tb = traceback(sg, ml, s, dj);
    return { reads: reads, s: s, k: k, dbg: dbg, sg: sg, ml: ml, dj: dj, cost: dj.dist[ml.sink], result: tb };
  }

  var api = {
    parseReads: parseReads, cleanSequence: cleanSequence, buildDeBruijn: buildDeBruijn,
    buildSequenceGraph: buildSequenceGraph, buildMultilayer: buildMultilayer,
    dijkstra: dijkstra, traceback: traceback, run: run
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.PMSB = api;
})(this);
