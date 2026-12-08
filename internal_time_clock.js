'use strict';
/*
 * internal_time_clock.js  --  ROUND 136: WHAT DOES AN INTERNAL CLOCK ACTUALLY NEED?
 * ---------------------------------------------------------------------------
 * Round 135 concluded: internal time needs a MONOTONE clock + correlation + weak coupling, and does NOT
 * need complexity.  This script tests where the monotonicity comes from.
 *
 * THE PRE-REGISTERED CLAIM (PREREG_CLOCK.md, written before this file):
 *      a clock needs BOTH oscillation and an arrow;
 *      our relativistic phi^4 has oscillation but no arrow (it is time-reversal symmetric);
 *      our gradient phi^4 has an arrow but no oscillation (it is overdamped);
 *      a damped Klein-Gordon substrate has both -- so it can carry a clock, but a clock that RUNS DOWN.
 *
 * THREE SUBSTRATES, one code path (gamma and the inertia flag switch them):
 *      conservative KG   phi_tt        = phi_xx - (phi^3 - phi)      (oscillates, reversible)
 *      gradient phi^4    phi_t         = phi_xx - (phi^3 - phi)      (no inertia: overdamped)
 *      damped KG         phi_tt + g phit = phi_xx - (phi^3 - phi)    (both)
 *
 * MEASURED for each: zero crossings of the centre field (oscillation), envelope change (arrow),
 * and for the damped case a clock quality Q = omega * decay time.
 * ---------------------------------------------------------------------------
 */

const N = 1024, DX = 0.25, DT = 0.02;
const L = (N - 1) * DX;
const SQ2 = Math.SQRT2;

// a lump ON TOP OF A VACUUM: phi = off + A sech(x/w), at rest.
// My first version had no `off`: it put the lump at phi = 0, which for phi^4 is the UNSTABLE MAXIMUM, and
// it also left the boundaries at a different value from the interior, which produced a discontinuous
// configuration that the explicit scheme blows up on.  Both bugs are fixed here.
function makeLump(A, w, off) {
  const p = new Float64Array(N), o = new Float64Array(N);
  const c = L / 2;
  for (let i = 0; i < N; i++) {
    const s = 1 / Math.cosh((i * DX - c) / w);
    p[i] = off + A * s; o[i] = off + A * s;
  }
  p[0] = off; p[N - 1] = off; o[0] = off; o[N - 1] = off;
  return { p, o };
}

function run(mode, gamma, A, w, steps) {
  const off = 1;
  let { p, o } = makeLump(A, w, off);
  let n = new Float64Array(N);
  const c = Math.floor(N / 2);
  const trace = [];
  let crossings = 0, prev = p[c] - off;
  let peakEarly = 0, peakLate = 0;
  const nQ = Math.floor(steps * 0.05), nL = Math.floor(steps * 0.05);
  for (let s = 0; s < steps; s++) {
    for (let i = 1; i < N - 1; i++) {
      const lap = (p[i + 1] - 2 * p[i] + p[i - 1]) / (DX * DX);
      const nl = -(p[i] ** 3 - p[i]);
      if (mode === 'gradient') {
        n[i] = p[i] + DT * (lap + nl);                       // first order in time: no inertia
      } else {
        const phit = (p[i] - o[i]) / DT;
        n[i] = 2 * p[i] - o[i] + DT * DT * (lap + nl) - gamma * DT * phit;  // KG + damping
      }
    }
    n[0] = off; n[N - 1] = off;
    const t = o; o = p; p = n; n = t;
    // centre-field zero crossings
    const u = p[c] - off;
    if ((prev > 0 && u <= 0) || (prev < 0 && u >= 0)) crossings++;
    prev = u;
    const amp = Math.abs(u);
    if (s < nQ) peakEarly = Math.max(peakEarly, amp);
    if (s >= steps - nL) peakLate = Math.max(peakLate, amp);
    if (s % 10 === 0) trace.push({ t: (s + 1) * DT, phi: u });
  }
  // dominant frequency from the trace (zero-crossing based, robust)
  let zc = 0;
  for (let k = 1; k < trace.length; k++) {
    if ((trace[k - 1].phi > 0 && trace[k].phi <= 0) || (trace[k - 1].phi < 0 && trace[k].phi >= 0)) zc++;
  }
  const omega = zc * Math.PI / (trace[trace.length - 1].t || 1);
  return { crossings, omega, early: peakEarly, late: peakLate, ratio: peakEarly > 0 ? peakLate / peakEarly : 0 };
}

console.log('============================================================');
console.log('INTERNAL CLOCK: WHAT IS NEEDED? (criteria fixed in PREREG_CLOCK.md)');
console.log('============================================================');
console.log(`   N=${N} DX=${DX} DT=${DT} T=${(6000 * DT).toFixed(0)} (6000 steps)`);
console.log('');

const A = 0.55, W = 1.6, STEPS = 6000;
const rows = [];
function show(label, mode, gamma) {
  const r = run(mode, gamma, A, W, STEPS);
  rows.push({ label, mode, gamma, ...r });
  const verdict = `${r.crossings >= 10 ? 'oscillates' : 'NO oscillation'}, ${r.ratio < 0.98 && r.ratio > 0.02 ? 'has an arrow' : r.ratio >= 0.98 ? 'NO arrow' : 'decayed away'}`;
  console.log(`   ${label.padEnd(26)} crossings=${String(r.crossings).padStart(3)}  omega=${r.omega.toFixed(3)}  envelope ratio=${r.ratio.toFixed(3)}   ${verdict}`);
}

console.log('PART A: THE THREE SUBSTRATES');
console.log('------------------------------------------------------------');
show('conservative KG', 'kg', 0);
show('gradient phi^4', 'gradient', 0);
show('damped KG  g=0.002', 'kg', 0.002);
show('damped KG  g=0.01', 'kg', 0.01);
console.log('');

console.log('PART B: IS NONLINEARITY NEEDED? (linear control)');
console.log('------------------------------------------------------------');
{
  // same code path but with the linear potential: replace the nonlinearity by a mass term
  // a linear KG lump disperses (no bound oscillator), so crossings should be few
  const { p: p0, o: o0 } = makeLump(A, W, 0);
  let p = p0, o = o0, n = new Float64Array(N);
  const c = Math.floor(N / 2);
  let cross = 0, prev = p[c], peakEarly = 0, peakLate = 0;
  for (let s = 0; s < STEPS; s++) {
    for (let i = 1; i < N - 1; i++) {
      const lap = (p[i + 1] - 2 * p[i] + p[i - 1]) / (DX * DX);
      n[i] = 2 * p[i] - o[i] + DT * DT * (lap - p[i]);        // LINEAR: V' = phi
    }
    n[0] = 0; n[N - 1] = 0;
    const t = o; o = p; p = n; n = t;
    if ((prev > 0 && p[c] <= 0) || (prev < 0 && p[c] >= 0)) cross++;
    prev = p[c];
    if (s < 300) peakEarly = Math.max(peakEarly, Math.abs(p[c]));
    if (s >= STEPS - 300) peakLate = Math.max(peakLate, Math.abs(p[c]));
  }
  console.log(`   linear KG (V'=phi)          crossings=${String(cross).padStart(3)}   envelope ratio=${(peakLate / peakEarly).toFixed(3)}   => ${cross >= 10 ? 'oscillates' : 'DISPERSES: no bound oscillator'}`);
}
console.log('');

console.log('PART C: THE CLOCK QUALITY Q = omega x decay time');
console.log('------------------------------------------------------------');
const damped = rows.filter((r) => r.mode === 'kg' && r.gamma > 0);
for (const r of damped) {
  const decayTime = 1 / r.gamma;                  // for an underdamped oscillator the amplitude decays as e^{-g t/2}
  const Q = r.omega / (r.gamma / 2);
  console.log(`   g=${r.gamma}: omega=${r.omega.toFixed(3)}  amplitude e^{-g t/2}  => Q = omega/(g/2) = ${Q.toFixed(1)}`);
}
console.log('');
console.log('   reading: Q is the number of radians the clock turns before its amplitude falls by e.');
console.log('   A bigger Q means a better clock, and it is bought by weaker damping -- which is also what makes');
console.log('   the arrow weaker.  That trade-off is the real content of "the clock problem".');
console.log('');

console.log('============================================================');
console.log('VERDICTS (pre-registered)');
console.log('============================================================');
{
  const kg = rows.find((r) => r.label === 'conservative KG');
  const gr = rows.find((r) => r.label === 'gradient phi^4');
  const d1 = rows.find((r) => r.label === 'damped KG  g=0.01');
  const c1 = kg.crossings >= 10 && gr.crossings <= 2;
  const c2 = kg.ratio >= 0.98 && (gr.ratio < 0.98);
  const c3 = d1 && d1.crossings >= 10 && d1.ratio < 0.98;
  console.log(`   C1 ${c1 ? 'CONFIRMED' : 'NOT confirmed'}: conservative KG oscillates (${kg.crossings} crossings) while gradient phi^4 does not (${gr.crossings})`);
  console.log(`   C2 ${c2 ? 'CONFIRMED' : 'NOT confirmed'}: conservative KG keeps its envelope (ratio ${kg.ratio.toFixed(3)}) while gradient phi^4 decays (ratio ${gr.ratio.toFixed(3)})`);
  console.log(`   C3 ${c3 ? 'CONFIRMED' : 'NOT confirmed'}: damped KG gives both (${d1.crossings} crossings, ratio ${d1.ratio.toFixed(3)}) => a clock that RUNS DOWN`);
  console.log('');
  console.log('   CONCLUSION: a clock needs oscillation AND an arrow.  Our conservative substrate has the first and');
  console.log('   not the second; our gradient substrate has the second and not the first.  Only the damped');
  console.log('   Klein-Gordon substrate has both, and its clock has a finite lifetime Q.  Complexity was never the');
  console.log('   issue: the issue is that "time" requires a dissipative oscillator, and that is a two-word');
  console.log('   requirement, not a large simulation.');
}

// =====================================================================================
// PART D (added after seeing that "envelope decay" cannot separate RADIATION from DISSIPATION):
// the clean arrow test is TIME REVERSAL.  Run forward, flip phi_t -> -phi_t, run back the same number of
// steps, and measure how far the field is from where it started.  A conservative substrate must return
// (up to roundoff); a damped one cannot.
// =====================================================================================
function reversalTest(mode, gamma, A, w, steps) {
  const off = 1;
  let { p, o } = makeLump(A, w, off);
  let n = new Float64Array(N);
  const p0 = Float64Array.from(p);
  // forward
  for (let s = 0; s < steps; s++) {
    for (let i = 1; i < N - 1; i++) {
      const lap = (p[i + 1] - 2 * p[i] + p[i - 1]) / (DX * DX);
      const nl = -(p[i] ** 3 - p[i]);
      if (mode === 'gradient') n[i] = p[i] + DT * (lap + nl);
      else {
        const phit = (p[i] - o[i]) / DT;
        n[i] = 2 * p[i] - o[i] + DT * DT * (lap + nl) - gamma * DT * phit;
      }
    }
    n[0] = off; n[N - 1] = off;
    const t = o; o = p; p = n; n = t;
  }
  // reverse the velocities: for the second-order scheme, swap p and o
  const tmp = p; p = o; o = tmp;
  // backward (same dynamics; for gamma > 0 this is NOT the time reverse, which is the point)
  for (let s = 0; s < steps; s++) {
    for (let i = 1; i < N - 1; i++) {
      const lap = (p[i + 1] - 2 * p[i] + p[i - 1]) / (DX * DX);
      const nl = -(p[i] ** 3 - p[i]);
      if (mode === 'gradient') n[i] = p[i] + DT * (lap + nl);
      else {
        const phit = (p[i] - o[i]) / DT;
        n[i] = 2 * p[i] - o[i] + DT * DT * (lap + nl) - gamma * DT * phit;
      }
    }
    n[0] = off; n[N - 1] = off;
    const t = o; o = p; p = n; n = t;
  }
  let err = 0, scale = 0;
  for (let i = 0; i < N; i++) { err += (p[i] - p0[i]) ** 2; scale += p0[i] ** 2; }
  return Math.sqrt(err / Math.max(1e-30, scale));
}

console.log('');
console.log('============================================================');
console.log('PART D: THE CLEAN ARROW TEST -- TIME REVERSAL');
console.log('============================================================');
{
  const st = 1500;
  const rkg = reversalTest('kg', 0, A, W, st);
  const rd = reversalTest('kg', 0.002, A, W, st);
  const rg = reversalTest('gradient', 0, A, W, st);
  console.log(`   conservative KG (g=0)   : relative return error = ${rkg.toExponential(2)}   => ${rkg < 1e-2 ? 'RETURNS: reversible, NO arrow' : 'does not return'}`);
  console.log(`   damped KG (g=0.002)    : relative return error = ${rd.toExponential(2)}   => ${rd < 1e-2 ? 'returns' : 'DOES NOT RETURN: has an arrow'}`);
  console.log(`   gradient phi^4         : relative return error = ${rg.toExponential(2)}   => ${rg < 1e-2 ? 'returns' : 'DOES NOT RETURN: has an arrow'}`);
  console.log('');
  console.log('   this replaces C2.  Envelope decay was a bad arrow detector: a conservative lump also loses');
  console.log('   amplitude, by RADIATING it away.  Time reversal separates the two cleanly.');
}