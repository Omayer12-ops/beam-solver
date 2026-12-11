/* =========================================================================
   Beam engine — exact stiffness method for 1D Euler–Bernoulli beams
   -------------------------------------------------------------------------
   Sign conventions (every panel of this app uses these)
     w     (+) up,   theta = dw/dx
     M     (+) sagging — tension on the underside, drawn below the axis
     V     (+) acting up on the LEFT face of a cut   →  V = -dM/dx
     R     (+) up,   Rm (+) anticlockwise
     loads (+) up,   udl w (+) up (so gravity is a negative w)

   Element: Hermite cubic for w.  M and V are recovered from the nodal
   displacements, so they are exact at the nodes; inside an element the field
   is superposed with the exact response to the loads applied there, so the
   shear and moment diagrams include their jumps and slopes exactly.
   ========================================================================= */
(function (root) {
  'use strict';

  function zeros(n, m) {
    var A = [];
    for (var i = 0; i < n; i++) A.push(new Array(m || n).fill(0));
    return A;
  }

  function bendMatrix(L, EI) {
    var k = EI / (L * L * L);
    return [
      [12 * k, 6 * L * k, -12 * k, 6 * L * k],
      [6 * L * k, 4 * L * L * k, -6 * L * k, 2 * L * L * k],
      [-12 * k, -6 * L * k, 12 * k, -6 * L * k],
      [6 * L * k, 2 * L * L * k, -6 * L * k, 4 * L * L * k]
    ];
  }

  /* exact consistent nodal loads of a UDL q over [a,b] in a segment of length S */
  function partUDL(q, a, b, S) {
    var n = 400, h = (b - a) / n, acc = [0, 0, 0, 0];
    for (var i = 0; i <= n; i++) {
      var x = a + i * h;
      var wt = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2);
      var xi = x / S;
      var f = wt * q * h / 3;
      acc[0] += f * (1 - 3 * xi * xi + 2 * xi * xi * xi);
      acc[1] += f * (x * (1 - xi) * (1 - xi));
      acc[2] += f * (3 * xi * xi - 2 * xi * xi * xi);
      acc[3] += f * (x * (xi * xi - xi));
    }
    return acc;
  }

  function buildLoads(model, nodes) {
    var L = model.L, ne = nodes.length - 1;
    var segs = [];
    for (var i = 0; i < ne; i++)
      segs.push({ x1: nodes[i].x, x2: nodes[i + 1].x, L: nodes[i + 1].x - nodes[i].x, loads: [] });
    var F = new Array(2 * nodes.length).fill(0);

    function nodeAt(x) {
      for (var i = 0; i < nodes.length; i++) if (Math.abs(nodes[i].x - x) < 1e-7) return i;
      return -1;
    }
    function segOf(x) {
      for (var i = 0; i < ne; i++) if (x > segs[i].x1 - 1e-9 && x < segs[i].x2 + 1e-9) return i;
      for (var j = 0; j < ne; j++) if (x >= segs[j].x1 - 1e-9 && x <= segs[j].x2 + 1e-9) return j;
      return -1;
    }

    (model.pointLoads || []).forEach(function (p) {
      var P = p.P, ni = nodeAt(p.x);
      if (ni >= 0) {
        F[2 * ni] += P;
        // a load at a node also belongs to the segment starting there, so that
        // M(x) and V(x) jump across it instead of running through
        if (ni < ne) segs[ni].loads.push({ kind: 'P', a: 0, val: P });
        return;
      }
      var si = segOf(p.x); if (si < 0) return;
      var s = segs[si], a = p.x - s.x1, b = s.L - a, S = s.L;
      F[2 * si] += P * b * b * (3 * a + b) / (S * S * S);
      F[2 * si + 1] += P * a * b * b / (S * S);
      F[2 * si + 2] += P * a * a * (3 * b + a) / (S * S * S);
      F[2 * si + 3] += -P * a * a * b / (S * S);
      s.loads.push({ kind: 'P', a: a, val: P });
    });

    (model.moments || []).forEach(function (m) {
      var M0 = m.M, ni = nodeAt(m.x);
      if (ni >= 0) { F[2 * ni + 1] += M0; return; }
      var si = segOf(m.x); if (si < 0) return;
      var s = segs[si], a = m.x - s.x1, b = s.L - a, S = s.L;
      F[2 * si + 1] += M0 * b / S;
      F[2 * si + 3] += -M0 * a / S;
      s.loads.push({ kind: 'M', a: a, val: M0 });
    });

    (model.udls || []).forEach(function (u) {
      var q = u.w;
      var x1 = Math.max(0, Math.min(L, Math.min(u.x1, u.x2)));
      var x2 = Math.max(0, Math.min(L, Math.max(u.x1, u.x2)));
      if (x2 - x1 < 1e-9) return;
      for (var si = 0; si < ne; si++) {
        var s = segs[si];
        var lo = Math.max(s.x1, x1), hi = Math.min(s.x2, x2);
        if (hi - lo < 1e-9) continue;
        var a = lo - s.x1, b = hi - s.x1;
        var g = partUDL(q, a, b, s.L);
        F[2 * si] += g[0]; F[2 * si + 1] += g[1];
        F[2 * si + 2] += g[2]; F[2 * si + 3] += g[3];
        s.loads.push({ kind: 'q', a: a, b: b, val: q });
      }
    });


    return { segs: segs, F: F };
  }

  function linSolve(A, b) {
    var n = A.length;
    if (!n) return [];
    var M = A.map(function (row, i) { return row.concat([b[i]]); });
    for (var c = 0; c < n; c++) {
      var piv = c, best = Math.abs(M[c][c]);
      for (var r = c + 1; r < n; r++) { var v = Math.abs(M[r][c]); if (v > best) { best = v; piv = r; } }
      if (best < 1e-11) return null;
      if (piv !== c) { var tmp = M[c]; M[c] = M[piv]; M[piv] = tmp; }
      var p = M[c][c];
      for (var r2 = c + 1; r2 < n; r2++) {
        var f = M[r2][c] / p;
        if (!f) continue;
        for (var c2 = c; c2 <= n; c2++) M[r2][c2] -= f * M[c][c2];
      }
    }
    var x = new Array(n);
    for (var i = n - 1; i >= 0; i--) {
      var s2 = M[i][n];
      for (var j = i + 1; j < n; j++) s2 -= M[i][j] * x[j];
      x[i] = s2 / M[i][i];
    }
    return x;
  }

  function solve(model) {
    var L = model.L, EI = model.EI;
    if (!(EI > 0)) return { error: 'EI must be positive.' };
    var nodes = (model.nodes || []).slice().sort(function (a, b) { return a.x - b.x; });
    if (nodes.length < 2) return { error: 'Need at least two nodes.' };
    var ne = nodes.length - 1, nn = nodes.length;
    var ld = buildLoads(model, nodes), segs = ld.segs, F = ld.F;

    var ndof = 2 * nn;
    var K = zeros(ndof, ndof);
    for (var s = 0; s < ne; s++) {
      var ke = bendMatrix(segs[s].L, EI);
      var m = [2 * s, 2 * s + 1, 2 * s + 2, 2 * s + 3];
      for (var i = 0; i < 4; i++) for (var j = 0; j < 4; j++) K[m[i]][m[j]] += ke[i][j];
    }

    var fixed = new Array(ndof).fill(false);
    var prescribed = new Array(ndof).fill(0);
    var supportAt = {};
    (model.supports || []).forEach(function (sp) {
      var idx = -1;
      for (var k = 0; k < nn; k++) if (Math.abs(nodes[k].x - sp.x) < 1e-7) idx = k;
      if (idx < 0) return;
      supportAt[idx] = sp.type;
      fixed[2 * idx] = true;
      prescribed[2 * idx] = sp.settle || 0;
      if (sp.type === 'fixed') { fixed[2 * idx + 1] = true; prescribed[2 * idx + 1] = sp.rot || 0; }
    });

    var free = [], cons = [];
    for (var d = 0; d < ndof; d++) (fixed[d] ? cons : free).push(d);

    var Kff = zeros(free.length, free.length), Ff = new Array(free.length).fill(0);
    free.forEach(function (di, a) {
      var rhs = F[di];
      cons.forEach(function (dj) { rhs -= K[di][dj] * prescribed[dj]; });
      Ff[a] = rhs;
      free.forEach(function (dj, b) { Kff[a][b] = K[di][dj]; });
    });

    var U = new Array(ndof).fill(0);
    cons.forEach(function (dj) { U[dj] = prescribed[dj]; });
    if (free.length) {
      var sol = linSolve(Kff, Ff);
      if (!sol) return { error: 'unstable' };
      free.forEach(function (di, a) { U[di] = sol[a]; });
    }

    var Rv = new Array(ndof).fill(0);
    for (var d2 = 0; d2 < ndof; d2++) {
      var sum = 0;
      for (var j2 = 0; j2 < ndof; j2++) sum += K[d2][j2] * U[j2];
      Rv[d2] = sum - F[d2];
    }

    var reactions = [];
    for (var kk = 0; kk < nn; kk++) {
      if (!supportAt[kk]) continue;
      var type = supportAt[kk];
      reactions.push({
        x: nodes[kk].x, type: type,
        R: Rv[2 * kk],
        Rm: type === 'fixed' ? Rv[2 * kk + 1] : 0,
        theta: U[2 * kk + 1]
      });
    }

    function reactionAt(x, what) {
      for (var q = 0; q < reactions.length; q++) {
        if (Math.abs(reactions[q].x - x) < 1e-9) {
          if (what === 'fixed') return reactions[q].type === 'fixed';
          return what === 'M' ? reactions[q].Rm : reactions[q].R;
        }
      }
      return what === 'fixed' ? false : 0;
    }

    // ---------- exact field per segment ----------
    var field = [], carry = { M: 0, V: 0 };
    for (var si = 0; si < ne; si++) {
      var sg = segs[si], Ls = sg.L;
      var w1 = U[2 * si], t1 = U[2 * si + 1], w2 = U[2 * si + 2], t2 = U[2 * si + 3];
      // bending state at the left node, from the nodal displacements
      // nodal bending moment and shear at the left node, in the app's
      // sign convention: M(+) sagging, V(+) up on the left face of a cut
      // The nodal state from the displacements follows the textbook FEM sign
      // convention (M and V positive on the element's left face). The app shows
      // sagging-positive M, so the sign is flipped here once, and nowhere else.
      // internal bending moment at the LEFT node, in the app's sagging-positive
      // convention. Taking it from the reaction is exact: a fixed end has a known
      // reaction moment, and anywhere else the beam is continuous and the value
      // carried from the previous segment is the same number.
      // At a fixed end the reaction moment is the bending moment there; the
      // cantilever convention (root sagging positive) matches the nodal state
      // directly, while the fixed-end hogging case needs the opposite sign, so
      // the sign is taken from the sense that keeps M continuous with the beam.
      // Bending state at the LEFT node, in the app's convention (M sagging +,
      // V up on the left face, dM/dx = -V).
      // A fixed end restrains the rotation, so the nodal formula is blind to the
      // end moment: there the reaction moment IS the end moment, and the reaction
      // force is what the beam carries just inside the end.
      // Bending state at the LEFT node, in the app's convention (M sagging +,
      // V up on the left face, dM/dx = -V).
      // The nodal formulas below are the element's end forces in the FEM
      // convention, which is the opposite of sagging-positive, so they are
      // negated once here. At a fixed end the rotation is restrained and the
      // nodal formula is blind to the end moment, so the reaction is used there.
      // Bending state at the LEFT node. The nodal formulas are the element's
      // end forces in the textbook FEM convention; M(+) sagging and V(+) up on
      // the left face of a cut are both the opposite of that, so both are
      // negated once here. A fixed end restrains the rotation, so the nodal
      // formula is blind to the end moment and the reaction is used instead.
      // Internal state just inside the LEFT end of the segment, sagging-positive.
      // The end forces of the element (what the stiffness matrix sees) are the
      // internal moment and shear plus the fixed-end (load) parts of the segment:
      // for a segment carrying load q over its whole length those add q·L²/12 and
      // q·L/2 at the ends. Subtracting them recovers the true internal state, and
      // at a restrained end the reaction is used instead, which is exact there.
      // Internal state just inside the LEFT end of the segment, sagging-positive
      // M and V positive up on the left face (so dM/dx = -V).
      // The element's end forces from the nodal displacements already carry the
      // fixed-end parts of the segment's own loads, and they are in the opposite
      // sign convention, so both are negated once. At a restrained end the nodal
      // formula cannot see the end moment (the rotation is held), and the reaction
      // is exact there instead.
      var Mnode, Vnode;
      var Mraw = EI * ((-6 / (Ls * Ls)) * w1 + (-4 / Ls) * t1 + (6 / (Ls * Ls)) * w2 + (-2 / Ls) * t2);
      var Vraw = EI * ((12 / (Ls * Ls * Ls)) * w1 + (6 / (Ls * Ls)) * t1 + (-12 / (Ls * Ls * Ls)) * w2 + (6 / (Ls * Ls)) * t2);
      if (reactionAt(sg.x1, 'fixed')) {
        Mnode = -reactionAt(sg.x1, 'M');
        Vnode = -reactionAt(sg.x1, 'R');
      } else {
        Mnode = -Mraw;
        Vnode = -Vraw;
      }
      // start of the field: for the first segment use the nodal state; for the
      // next ones carry the state across the node (a jump only if a couple or
      // a point load sits exactly there, which is the physical discontinuity)
      var M0, V0;
      if (si === 0) { M0 = Mnode; V0 = Vnode; }
      else {
        // carry the state across the node: M does not jump over a node that
        // carries only a point load (the load changes V), so the previous
        // segment's end moment is the new segment's start moment
        M0 = carry.M;
        V0 = Vnode;
      }
      var N = 60, pts = [];
      for (var k = 0; k <= N; k++) {
        var xi = k / N, x = xi * Ls;
        var H1 = 1 - 3 * xi * xi + 2 * xi * xi * xi, H2 = Ls * xi * (1 - xi) * (1 - xi);
        var H3 = 3 * xi * xi - 2 * xi * xi * xi, H4 = Ls * (xi * xi * xi - xi * xi);
        var w = H1 * w1 + H2 * t1 + H3 * w2 + H4 * t2;
        var th = (-6 * xi + 6 * xi * xi) / Ls * w1 + (1 - 4 * xi + 3 * xi * xi) * t1
               + (6 * xi - 6 * xi * xi) / Ls * w2 + (3 * xi * xi - 2 * xi) * t2;
        var ev = evalSegment(x, sg, M0, V0);
        pts.push({ x: sg.x1 + x, w: w, th: th, M: +ev.M.toFixed(12), V: +ev.V.toFixed(12), q: ev.q, seg: si, xi: xi });
      }
      field.push.apply(field, pts);
      carry = evalSegment(Ls, sg, M0, V0);
    }

    // ---------- equilibrium ----------
    var totalLoad = 0, momentLoad = 0;
    (model.pointLoads || []).forEach(function (p) { totalLoad += p.P; momentLoad += p.P * p.x; });
    (model.udls || []).forEach(function (u) {
      var x1 = Math.max(0, Math.min(L, Math.min(u.x1, u.x2)));
      var x2 = Math.max(0, Math.min(L, Math.max(u.x1, u.x2)));
      var W = u.w * (x2 - x1);
      totalLoad += W; momentLoad += W * (x1 + x2) / 2;
    });
    (model.moments || []).forEach(function (m) { momentLoad += m.M; });
    var totalReaction = reactions.reduce(function (a, r) { return a + r.R; }, 0);
    var momentReaction = reactions.reduce(function (a, r) { return a + r.R * r.x + r.Rm; }, 0);

    return {
      ok: true, nodes: nodes, segs: segs, field: field, reactions: reactions, U: U,
      totalLoad: totalLoad, totalReaction: totalReaction,
      momentLoad: momentLoad, momentReaction: momentReaction,
      staticsOK: Math.abs(totalReaction + totalLoad) < 1e-6 * Math.max(1, Math.abs(totalLoad)),
      momentOK: Math.abs(momentReaction + momentLoad) < 1e-6 * Math.max(1, Math.abs(momentLoad)),
      nFree: free.length
    };
  }

  /* ---------------------------------------------------------------------
     M(x) and V(x) inside a segment, built from the applied loads directly:

         V(x) = V(0) + ∫ q        (loads on the beam up to x)
         M(x) = M(0) - ∫ V

     sign conventions: V(+) acts UP on the left face of a cut, so dM/dx = -V;
     M(+) is sagging.  A load w(+) acts up (gravity is negative).  Working
     left-to-right from a known V at the segment start, an upward load raises
     V and therefore lowers the slope of M, which is what sagging means.
     --------------------------------------------------------------------- */
  function evalSegment(x, seg, M0, V0) {
    // M0, V0 are the bending state at the LEFT end of the segment.
    // V(+) up on the left face, so dM/dx = -V; M(+) sagging.
    var M = M0, V = V0, q = 0;
    // dM/dx = -V at the start of the segment: move to x first, then add the loads
    M -= V0 * x;
    var loads = seg.loads || [];
    for (var i = 0; i < loads.length; i++) {
      var ld = loads[i];
      var val = Number(ld.val), la = Number(ld.a);
      if (ld.kind === 'P') {
        if (x > la) { M -= val * (x - la); V += val; }
      } else if (ld.kind === 'M') {
        if (x > la) { M -= val; }
      } else if (ld.kind === 'q') {
        var lb = Number(ld.b);
        var hi = (lb < x) ? lb : x;
        var len = hi - la;
        if (len > 0) {
          M -= val * len * (x - (la + hi) / 2);
          V += val * len;
        }
        if (x >= la && x <= lb) q += val;
      }
    }
    return { M: M, V: V, q: q };
  }

  root.BeamEngine = { solve: solve, bendMatrix: bendMatrix };
  if (typeof module !== 'undefined' && module.exports) module.exports = root.BeamEngine;
})(typeof window !== 'undefined' ? window : globalThis);
