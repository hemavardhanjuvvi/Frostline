// SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
// The model of frostline/packs.py, box.py and kinetics.py, small enough to run live in a page.
// tests/test_demo.py checks it against the Python code.
(function (root) {
  "use strict";
  const LATENT = 333550, ICE = 2050, WATER = 4186, R = 8.314462618, K = 273.15;
  const SIZE = { count: 4, kg: 0.4, length: 0.163, width: 0.09 };
  const MASS = SIZE.count * SIZE.kg;
  const thick = SIZE.kg / 917 / (SIZE.length * SIZE.width);
  const AREA = SIZE.count * 2 * (SIZE.length * SIZE.width + SIZE.width * thick + SIZE.length * thick);

  const iceTemperature = (h) => (h < 0 ? h / (MASS * ICE) : h <= MASS * LATENT ? 0 : (h - MASS * LATENT) / (MASS * WATER));

  // Minutes on a table until a fraction of the ice has melted.
  function minutesTo(melted, p) {
    const g = p.film * p.exposed * AREA;
    return (MASS * ICE / g * Math.log((p.room + p.freezer) / p.room) + melted * MASS * LATENT / (g * p.room)) / 60;
  }
  // Heat in the packs after some minutes on a table, J, counted from solid ice at 0 degC.
  function conditioned(minutes, p) {
    const g = p.film * p.exposed * AREA, c = MASS * ICE, toZero = 60 * minutesTo(0, p), s = 60 * minutes;
    if (s < toZero) return c * (p.room - (p.room + p.freezer) * Math.exp(-g * s / c));
    const melted = g * p.room * (s - toZero), full = MASS * LATENT;
    // All melted: the water then warms towards the room.
    return melted <= full ? melted : full + MASS * WATER * p.room * (1 - Math.exp(-(melted - full) / (p.room * MASS * WATER)));
  }

  const day = (mean, swing) => (h) => mean + swing * Math.sin(2 * Math.PI * (h + 7 - 15 + 6) / 24);

  // VVM30: 30 days at 37 degC and 193 days at 25 degC (WHO PQS E006/IN05.4, table 1a).
  const EA = R * Math.log(193 / 30) / (1 / (25 + K) - 1 / (37 + K));
  const vvm30 = (t) => Math.exp(-EA / R * (1 / (t + K) - 1 / (37 + K))) / 30; // share per day

  // A water jacket reacts within seconds, so its step is solved exactly instead of being stepped through.
  // Heat w (J, from solid ice at 0) of m kg gains P - G T watts for s seconds. Returns the new heat and the mean temperature.
  function soak(w, m, P, G, s) {
    const w0 = w, full = m * LATENT; let left = s;
    for (let i = 0; i < 6 && left > 0; i++) {
      if (w >= 0 && w <= full && !(w === full && P > 0) && !(w === 0 && P < 0)) { const room = P > 0 ? full - w : w, t = P === 0 ? Infinity : room / Math.abs(P); if (t >= left) { w += P * left; left = 0; } else { w = P > 0 ? full : 0; left -= t; } continue; }
      const wet = w >= full, c = m * (wet ? WATER : ICE), base = wet ? full : 0, T = (w - base) / c, end = P / G, k = G / c;
      const t = (wet ? end < 0 && T > 0 : end > 0 && T < 0) ? Math.log((T - end) / -end) / k : Infinity;
      if (t > left) { w = base + c * (end + (T - end) * Math.exp(-k * left)); left = 0; } else { w = base; left -= t; }
    }
    return [w, (P * s - (w - w0)) / (G * s)];
  }

  // p: wall, pack_air, vial_air, touching, contact. heat: from conditioned(). openings: [hour, seconds].
  // p.jacket: kg of water between the packs and the vials, starting at p.room, with p.pack_jacket W/K to the packs.
  function carry(p, heat, hours, outside, openings = [], step = 0.02, start = 5) {
    const kg = 0.6, cm = kg * (1 - p.touching) * WATER / 3600, ce = kg * p.touching * WATER / 3600;
    const km = p.vial_air * (1 - p.touching), ke = p.vial_air * p.touching;
    const cuts = [...new Set([0, hours, ...(p.jacket ? [Math.min(1, hours)] : []), ...openings.flatMap(([h, s]) => [Math.min(h, hours), Math.min(h + s / 3600, hours)])])].sort((a, b) => a - b);
    let y = [start, start, heat, 0];
    const out = { t: [0], middle: [start], edge: [start], heat: [heat], monitor: [0], liner: [p.jacket ? p.room : null], coldest: start, below: null };
    let wet = p.jacket ? p.jacket * (LATENT + WATER * p.room) : 0, film = 0;
    const f = (t, y, wall) => {
      const pack = iceTemperature(y[2]), ice = p.jacket ? film : pack;
      const air = (wall * outside(t) + p.pack_air * ice + km * y[0] + ke * y[1]) / (wall + p.pack_air + km + ke);
      const touch = p.contact * (y[1] - ice);
      return [km * (air - y[0]) / cm, (ke * (air - y[1]) - touch) / ce, 3600 * (p.jacket ? p.pack_jacket * (film - pack) : p.pack_air * (air - ice) + touch), vvm30(Math.max(y[0], y[1])) / 24];
    };
    const add = (y, k, h) => y.map((v, i) => v + h * k[i]);
    for (let c = 1; c < cuts.length; c++) {
      const a = cuts[c - 1], b = cuts[c], fine = p.jacket && a < 1, n = Math.max(1, Math.ceil((b - a) / (fine ? Math.min(step, 0.005) : step))), h = (b - a) / n, mid = (a + b) / 2;
      const wall = p.wall + (openings.some(([o, s]) => o <= mid && mid < o + s / 3600) ? 5 : 0);
      for (let i = 0; i < n; i++) {
        const t = a + i * h, go = () => { const k1 = f(t, y, wall), k2 = f(t + h / 2, add(y, k1, h / 2), wall), k3 = f(t + h / 2, add(y, k2, h / 2), wall), k4 = f(t + h, add(y, k3, h), wall); return y.map((v, j) => v + h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j])); };
        if (p.jacket) { // jacket first with the others as they are, then once more with their mean over the step
          const S = wall + p.pack_air + km + ke, G = p.pack_jacket + p.pack_air * (1 - p.pack_air / S) + p.contact, amb = outside(t + h / 2); let z = y, w = wet;
          for (let r = 0; r < 3; r++) { const m = y.map((v, j) => (v + z[j]) / 2), P = p.pack_jacket * iceTemperature(m[2]) + p.pack_air * (wall * amb + km * m[0] + ke * m[1]) / S + p.contact * m[1]; [w, film] = soak(wet, p.jacket, P, G, 3600 * h); z = go(); }
          y = z; wet = w;
        } else y = go();
        out.t.push(t + h); out.middle.push(y[0]); out.edge.push(y[1]); out.heat.push(y[2]); out.monitor.push(y[3]); out.liner.push(p.jacket ? film : null);
        const low = Math.min(y[0], y[1]);
        if (low < out.coldest) out.coldest = low;
        if (out.below === null && low < -0.5) out.below = t + h;
      }
    }
    return out;
  }

  // Same ranges as frostline/survey.py. They are judgement, not measurements.
  const RANGES = { wall: [0.2, 1], pack_air: [1, 6], vial_air: [0.2, 2], touching: [0.1, 0.5], contact: [0.05, 1], film: [6, 14], exposed: [0.5, 1], pack_jacket: [5, 50] };
  function carriers(n, seed = 1) { // Latin hypercube, uniform in the logarithm
    let a = seed;
    const u = () => { a = (a + 0x6d2b79f5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    const all = Array.from({ length: n }, () => ({}));
    for (const [k, [lo, hi]] of Object.entries(RANGES)) {
      const order = Array.from({ length: n }, (_, i) => i);
      for (let i = n - 1; i > 0; i--) { const j = Math.floor(u() * (i + 1)); [order[i], order[j]] = [order[j], order[i]]; }
      all.forEach((p, i) => { p[k] = lo * (hi / lo) ** ((order[i] + u()) / n); });
    }
    return all;
  }

  root.Frostline = { minutesTo, conditioned, carry, day, carriers, iceTemperature, RANGES, MASS, LATENT };
  if (typeof module !== "undefined") module.exports = root.Frostline;
})(typeof window !== "undefined" ? window : globalThis);
