'use strict';
const $ = id => document.getElementById(id), SKY = window.SKY, TAU = Math.PI * 2;
const clamp = (v, a, b) => Math.min(b, Math.max(a, v)), mix = (a, b, f) => a + (b - a) * f;
const smooth = (a, b, v) => { v = clamp((v - a) / (b - a), 0, 1); return v * v * (3 - 2 * v); };
const CMBR = 13.884e6, HOR = 14.165e6; // comoving kpc, Planck 2018: last scattering and particle horizon
const TSUN = 4.925491e-6, DAY = 86400, YEAR = 365.25 * DAY; // GMsun/c^3 in s
const km = (m, k) => k === 'BH' ? 2.953 * m : 12;
const R0 = 8.178, CAM = 3, TANF = Math.tan(20 * Math.PI / 180), MPC = 1000;
const KM = 1 / 3.0856776e16, AU = 1.495978707e8 * KM; // in kpc
const COL = { gwbh: '#35bdf8', gwns: '#f0963a', embh: '#f2487f', emns: '#e3ee9a', gaia: '#1fd1ac' };
const STAR = [['O star', '#9fc0ff', 5.5], ['Wolf', '#8fd6ff', 4], ['B star', '#bcd0ff', 4.5], ['A', '#e6ecff', 3.5], ['giant', '#ff9a5c', 5.5], ['white dwarf', '#dff3ff', 1.3],
  ['subdwarf', '#a9c8ff', 1.8], ['stripped', '#ffb27a', 1.5], ['low-mass', '#ffa45e', 2.2], ['main-sequence', '#ffe2a0', 2.6], ['', '#dfe8ee', 1.5]];
const reduced = matchMedia('(prefers-reduced-motion: reduce)').matches;

/* ---------- data prep (positions in kpc with the Sun at the origin and the Galactic center at +x, clock in days since GW150914) ---------- */
const flat = (p, d) => { const x = p[0] + R0, r = Math.hypot(x, p[1]); return [d * x / r, d * p[1] / r, 0]; };
const EM = SKY.em.map((o, i) => {
  const far = o.d > 40, q = far ? flat(o.p, o.d) : [o.p[0] + R0, o.p[1], o.p[2]], M = (o.m || 8) + (o.m2 || 0);
  const a = o.P ? Math.cbrt(M * (o.P / 365.25) ** 2) : 0, st = STAR.find(s => (o.c || '').includes(s[0]));
  return { ...o, far, x: q[0], y: q[1], z: q[2], M, sep: 5 + 4.5 * Math.log10(Math.max(a, .003) / .003), star: st, ph: i * 2.399, hue: i * 1.7,
    f: o.k === 'BH' ? (o.g === 'Gaia BH' ? 'gaiabh' : o.m ? 'embh' : 'cbh') : o.g === 'Gaia NS candidate' ? 'cns' : 'emns', cand: o.k === 'BH' ? o.g !== 'Gaia BH' && !o.m : o.g === 'Gaia NS candidate',
    col: o.g.startsWith('Gaia') ? COL.gaia : o.k === 'BH' ? COL.embh : COL.emns };
});
const GW = SKY.gw.filter(e => e.m1).map(e => {
  const l = e.az * Math.PI / 180, d = e.dc * MPC, M = e.m1 + e.m2;
  return { ...e, gw: 1, red: e.z, M, x: d * Math.cos(l), y: d * Math.sin(l), z: 0, d, ph: e.az, tM: M * TSUN * (1 + e.z), tC: (e.mc || M * .43) * TSUN * (1 + e.z), k4: 51.2 * e.m1 * e.m2 * M * TSUN ** 3, kmR: km(e.m1, e.c1) + km(e.m2, e.c2), mend: (e.mf || .95 * M) * TSUN * (1 + e.z),
    f: e.c2 === 'BH' ? 'bbh' : e.c1 === 'NS' ? 'bns' : 'nsbh' };
}).sort((a, b) => a.t - b.t);
// Sgr A*: GRAVITY 2023 mass. M87*: EHT 2019 mass and distance; Galactic longitude 283.8 deg.
const SMBH = { k: 'BH', g: 'Supermassive black hole', f: 'smbh', smbh: 1, lo: null, hi: null, s: 'measured', a: 0, P: null, e: 0, c: '', col: '#ffb15c' };
EM.push({ ...SMBH, n: 'Sgr A*', alt: 'sagittarius a star milky way center', m: 4.3e6, d: R0, x: R0, y: 0, z: 0, note: 'The black hole at the center of the Milky Way. Not drawn to the same scale as the others: it would be hundreds of thousands of times larger.' },
  { ...SMBH, n: 'M87*', alt: 'virgo a messier 87 powehi', m: 6.5e9, d: 16800, far: true, x: 16800 * Math.cos(4.953), y: 16800 * Math.sin(4.953), z: 0, note: 'The first black hole ever imaged. Not drawn to the same scale as the others: it would be hundreds of millions of times larger.' });
for (const b of SKY.smbh) { const q = flat(b.p, b.d); EM.push({ ...SMBH, ...b, red: b.z, far: true, x: q[0], y: q[1], z: 0, s: '', note: b.note }); }
Object.assign(EM.find(o => o.n === 'M87*'), { ty: 'ej', r: 35 });
const NOMASS = SKY.gw.filter(e => !e.m1), TLAST = SKY.gw.reduce((m, e) => Math.max(m, e.t), 0);
// Leading-order (Newtonian) inspiral, tau = observed seconds to merger: orbital phase counted back from merger, orbits per second, separation in km
const orbPhase = (e, tau) => (tau / (5 * e.tC)) ** .625, orbFreq = (e, tau) => .625 * orbPhase(e, tau) / tau / TAU, orbSep = (e, tau) => 299792 * (e.k4 * tau) ** .25;
const PSR = SKY.psr.filter(p => Math.hypot(p[1], p[2]) < 40).map(p => [p[0], p[1] + R0, ...p.slice(2)]), PS = new Float32Array(PSR.length * 2);
const GAL = SKY.gal.map(g => ({ ...g, q: flat(g.p, g.d) }));
const GROUPS = [['Black holes', 'bh', '#c9d6de', [['bbh', 'Merging pairs', 'bh', COL.gwbh], ['embh', 'Stellar mass', 'bh', COL.embh], ['gaiabh', 'Gaia', 'bh', COL.gaia], ['smbh', 'Supermassive', 'bh', '#ffb15c'], ['cbh', 'Candidates', 'bh', '#7d90a0']]],
  ['Neutron stars', 'ns', '#c9d6de', [['bns', 'Merging pairs', 'ns', COL.gwns], ['emns', 'With measured masses', 'ns', COL.emns], ['psr', 'Other pulsars', 'ns', '#7f8f72'], ['cns', 'Candidates', 'ns', COL.gaia]]],
  ['Mixed mergers', 'bh', COL.gwns, [['nsbh']]]];
const on = {}, box = {};
for (const [name, cls, col, kids] of GROUPS) {
  const row = (text, cl, cc, n, sub) => { const el = document.createElement('label'); if (sub) el.className = 'kid'; el.innerHTML = `<input type="checkbox"><i class="sw ${cl}" style="--c:${cc}"></i>${text}<span class="ct num">${n.toLocaleString('en-US')}</span>`; $('filters').append(el); return el.firstChild; };
  const count = k => k === 'psr' ? PSR.length : EM.filter(o => o.f === k).length + GW.filter(o => o.f === k).length, top = row(name, cls, col, kids.reduce((a, k) => a + count(k[0]), 0)); top.parentNode.className = 'top';
  const sync = () => { const v = kids.map(k => on[k[0]]); top.checked = v.some(Boolean); top.indeterminate = top.checked && !v.every(Boolean); };
  for (const [k, text, cl, cc] of kids) { on[k] = k !== 'cbh' && k !== 'cns'; const b = box[k] = text ? row(text, cl, cc, count(k), true) : top; b.checked = on[k]; if (text) b.onchange = () => { on[k] = b.checked; sync(); }; }
  // Turning a group on brings back everything in it except candidates, which have to be asked for.
  top.onchange = () => { const all = kids.every(k => on[k[0]]), part = kids.filter(k => on[k[0]]).length, v = part === 0 || (!all && kids.some(k => !on[k[0]] && k[0] !== 'cbh' && k[0] !== 'cns')); for (const [k] of kids) { on[k] = v && k !== 'cbh' && k !== 'cns'; box[k].checked = on[k]; } sync(); };
  sync();
}
const stars = $('stars'), disk = $('disk');

/* ---------- state ---------- */
const at0 = (S, oy = 0) => ({ ox: 0, oy, S });
const VIEWS = { ligo: at0(4.2 * KM), earth: at0(1.25e4 * KM, -4500 * KM), solar: at0(6 * AU), sun: at0(.8), mw: at0(18), lg: at0(950), cosmos: at0(1.7e6), edge: at0(1.75e7, -2.2e6) };
const PITCH = { ligo: .8, earth: .7, solar: .95, sun: .95, mw: .95, lg: .9, cosmos: .68, edge: .74 };
const cam = { x: 0, y: 0, ...VIEWS.mw, pitch: .95, yaw: 0 }; let goal = null;
let tour = null, t = -10, playing = !reduced, rate = 1, want = 1, T1 = TLAST + 8, hk = 1, sel = null, W, H, F, dpr, hits = [], mouse = null;
const hash = new URLSearchParams(location.hash.slice(1));
if (VIEWS[hash.get('view')]) Object.assign(cam, VIEWS[hash.get('view')], { pitch: PITCH[hash.get('view')] });
for (const k of ['S', 'ox', 'oy', 'pitch', 'yaw']) if (hash.has(k)) cam[k] = +hash.get(k);
if (hash.has('t')) t = +hash.get('t'); if (hash.get('paused')) playing = false;

/* ---------- camera: sheet is the x-y plane, one scene unit = cam.S kpc ---------- */
let eye, rt, up, fw;
function basis() {
  const cp = Math.cos(cam.pitch), sp = Math.sin(cam.pitch), cy = Math.cos(cam.yaw), sy = Math.sin(cam.yaw);
  eye = [CAM * cp * sy, -CAM * cp * cy, CAM * sp]; fw = [-cp * sy, cp * cy, -sp]; rt = [cy, sy, 0]; up = [-sp * sy, sp * cy, cp];
}
const P = { x: 0, y: 0, s: 1, ok: false };
function proj(x, y, z) {
  const a = x - eye[0], b = y - eye[1], c = z - eye[2], d = a * fw[0] + b * fw[1] + c * fw[2];
  P.ok = d > .15; P.s = F / d; P.x = W / 2 + (a * rt[0] + b * rt[1]) * P.s; P.y = H / 2 - (a * up[0] + b * up[1] + c * up[2]) * P.s; return P;
}
const world = (x, y, z) => proj((x - cam.x) / cam.S, (y - cam.y) / cam.S, z / cam.S + height((x - cam.x) / cam.S, (y - cam.y) / cam.S));
function ground(px, py) {
  const a = (px - W / 2) / F, b = (H / 2 - py) / F, d = [0, 1, 2].map(i => fw[i] + a * rt[i] + b * up[i]);
  if (d[2] > -.05) return null; const k = -eye[2] / d[2]; return [eye[0] + k * d[0], eye[1] + k * d[1]];
}

const big = v => (+v.toPrecision(3)).toLocaleString('en-US', { maximumFractionDigits: 3 });
/* ---------- solar system: JPL mean elements (J2000), in the plane of the sheet, with the Galactic center's ecliptic longitude along +x ---------- */
const RAD = Math.PI / 180, J0 = (SKY.t0 - Date.UTC(2000, 0, 1, 12)) / 864e5, GCL = 266.84, years = d => d < 700 ? `${big(d)} days` : `${big(d / 365.25)} years`;
const bodyOf = (n, R, col, a, e, L, w, Ld, sub = 'Planet') => { const P = Ld ? 360 * 36525 / Ld : null; return { body: 1, n, R: R * KM, col, a: a * AU, e, L, w, Ld, P, x: 0, y: 0, z: 0, fast: false,
  info: { sub, note: '', rows: [['Radius', `${R.toLocaleString('en-US')} km`], ...(P ? [['Orbital period', years(P)], [n === 'Moon' ? 'Distance from Earth' : 'Mean distance from Sun', n === 'Moon' ? '384,400 km' : `${big(a)} AU`], ['Eccentricity', +e.toFixed(4)]] : [])] } }; };
const SUN = bodyOf('Sun', 695700, '#ffe9a8', 0, 0, 0, 0, 0, 'Star'), PLANETS = [
  bodyOf('Mercury', 2440, '#b9aca0', .38709927, .20563593, 252.2503235, 77.45779628, 149472.67411175), bodyOf('Venus', 6052, '#f0d9a6', .72333566, .00677672, 181.9790995, 131.60246718, 58517.81538729),
  bodyOf('Earth', 6371, '#6fb4ff', 1.00000261, .01671123, 100.46457166, 102.93768193, 35999.37244981), bodyOf('Mars', 3390, '#e8794e', 1.52371034, .0933941, -4.55343205, -23.94362959, 19140.30268499),
  bodyOf('Jupiter', 69911, '#dcb98e', 5.202887, .04838624, 34.39644051, 14.72847983, 3034.74612775), bodyOf('Saturn', 58232, '#e8d29a', 9.53667594, .05386179, 49.95424423, 92.59887831, 1222.49362201),
  bodyOf('Uranus', 25362, '#a6e3e6', 19.18916464, .04725744, 313.23810451, 170.9542763, 428.48202785), bodyOf('Neptune', 24622, '#5f86f5', 30.06992276, .00859048, -55.12002969, 44.96476227, 218.45945325)];
const EARTH = PLANETS[2], MOON = bodyOf('Moon', 1737, '#c9ccd2', 384400 * KM / AU, 0, 218.316, 0, 13.176396 * 36525, 'Moon of Earth'), BODIES = [SUN, ...PLANETS, MOON];
SUN.info.note = 'The center of this map.'; EARTH.info.note = 'Zoom in to find LIGO, Virgo, KAGRA and GEO600.';
const orbit = (b, E) => { const p = b.a * (Math.cos(E) - b.e), q = b.a * Math.sqrt(1 - b.e * b.e) * Math.sin(E), w = (b.w - GCL) * RAD, C = Math.cos(w), D = Math.sin(w); return [p * C - q * D, p * D + q * C]; };
function moveBodies() {   // a body turning too fast to follow is drawn as a blur, and holds still for the camera
  for (const b of BODIES) {
    if (!b.P) continue; b.fast = playing && rate / b.P > 3; if (!b.fast || !b.x) { const M = ((b.L - b.w + b.Ld * (t + J0) / 36525) % 360) * RAD; [b.rx, b.ry] = orbit(b, kepler(M, b.e)); }
    b.x = b.rx; b.y = b.ry; if (b === MOON) { b.x += EARTH.x; b.y += EARTH.y; }
  }
}
// The camera sits at an anchor plus an offset. The anchor is the Sun, sliding over to Earth on the way in, or else a chosen body.
let foc = null;
const home = S => { const w = 1 - smooth(Math.log(.1 * AU), Math.log(1.5 * AU), Math.log(S)); return [EARTH.x * w, EARTH.y * w]; };
const anchor = () => foc ? [foc.x, foc.y] : home(cam.S);
function place() { const a = anchor(); cam.x = a[0] + cam.ox; cam.y = a[1] + cam.oy; }
function setFoc(b) { foc = b; const a = anchor(); cam.ox = cam.x - a[0]; cam.oy = cam.y - a[1]; }

/* ---------- detectors: position, arm length (km) and arm azimuths (degrees east of north) ---------- */
const det = (n, alt, lat, lon, len, A, soil, sub, where) => ({ det: 1, n, alt, lat, lon, len, A, soil, info: { sub, rows: [['Place', where], ['Latitude, longitude', `${Math.abs(lat).toFixed(2)}° N, ${Math.abs(lon).toFixed(2)}° ${lon < 0 ? 'W' : 'E'}`], ['Arm length', len < 1 ? `${len * 1000} m` : `${len} km`]], note: 'The arms are shown stretching about 10²⁰ times more than they really do.' } });
const DETS = [det('LIGO Hanford', 'ligo lho h1 washington', 46.455, -119.408, 4, [324, 234], [.40, .34, .22], 'Gravitational-wave detector', 'Washington, USA'), det('LIGO Livingston', 'ligo llo l1 louisiana', 30.563, -90.774, 4, [252.3, 162.3], [.13, .25, .12], 'Gravitational-wave detector', 'Louisiana, USA'),
  det('Virgo', 'ego cascina pisa v1', 43.631, 10.504, 3, [19.4, 289.4], [.27, .31, .15], 'Gravitational-wave detector', 'Cascina, Italy'), det('KAGRA', 'kamioka k1', 36.412, 137.306, 3, [60.4, 330.4], [.12, .23, .13], 'Gravitational-wave detector, underground', 'Kamioka, Japan'), det('GEO600', 'geo hannover g1', 52.247, 9.808, .6, [68.4, 334.1], [.22, .31, .14], 'Gravitational-wave detector', 'Near Hannover, Germany')];
let site = DETS[1]; const top0 = { lat: site.lat, lon: site.lon, soil: [...site.soil] }; let gU, gE, gN;   // globe axes: up, east, north at the point on top
const sph = (la, lo) => [Math.cos(la * RAD) * Math.cos(lo * RAD), Math.cos(la * RAD) * Math.sin(lo * RAD), Math.sin(la * RAD)], dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
// Frame both arms of the current site.
const siteView = () => { const k = site.len * .3 * KM, [a, b] = site.A.map(v => v * RAD); return { ox: (Math.sin(a) + Math.sin(b)) * k, oy: (Math.cos(a) + Math.cos(b)) * k, S: (site.len * 1.05 + .05) * KM, pitch: PITCH.ligo }; };
const setSite = d => { site = d; };
function turnGlobe(dt) {
  const k = 1 - Math.exp(-dt * 4), dl = ((site.lon - top0.lon) % 360 + 540) % 360 - 180; top0.lat += (site.lat - top0.lat) * k; top0.lon += dl * k; top0.soil = top0.soil.map((v, i) => mix(v, site.soil[i], k));
  const a = top0.lon * RAD; gU = sph(top0.lat, top0.lon); gE = [-Math.sin(a), Math.cos(a), 0]; gN = sph(top0.lat + 90, top0.lon);
}
const local = v => [dot(v, gE), dot(v, gN), dot(v, gU)];
function sunDir() {   // where the Sun is overhead right now, from the low-precision almanac formulas
  const n = t + J0, g = (357.528 + .9856003 * n) % 360 * RAD, l = ((280.46 + .9856474 * n) % 360 + 1.915 * Math.sin(g) + .02 * Math.sin(2 * g)) * RAD, ob = 23.439 * RAD;
  return local(sph(Math.asin(Math.sin(ob) * Math.sin(l)) / RAD, Math.atan2(Math.cos(ob) * Math.sin(l), Math.cos(l)) / RAD - (280.46062 + 360.98564737 * n) % 360));
}

/* ---------- clock: t and rate are in days, rate per second of viewing ---------- */
const LIGHT = 307, GYR = 365.25e9;   // light covers 307 comoving Mpc per billion years
const FAST = 3;                      // cycles per second of viewing above which motion is shown as a blur
// Waves always move at the true speed of light for the clock. Where that is too slow to see (the Milky Way at a day per second) a front lights up in place
// as it passes Earth, and where it is too fast to see it flashes once there. Mergers only go off when asked for: see live.
// Close to Earth the clock itself slows down while a wave passes (see passing()).
const vel = LIGHT / GYR, NEARBY = 3e6 * KM, PACE = .073 / DAY, SLOWEST = () => Math.max(PACE, .75 * cam.S / LS / DAY);
let still = 0, quick = false;   // still: 1 when waves are too slow on screen to be seen moving; quick: too fast
let slowed = null;   // the event the clock is slowed down for
function tick() { const v = vel * MPC * rate / cam.S; still = 1 - smooth(-6, -4, Math.log(v)); quick = v > 60; T1 = TLAST + 8 * want; }   // v: scene units per second of viewing
const launch = e => e.t - e.d / MPC / vel;
// Near Earth: brake as the next wave comes in, let it pass at a pace the eye can follow, then return to the chosen rate. Faster than ten days per second there is no time to stop.
function passing(dt) {
  const base = SLOWEST(), was = slowed; slowed = null; if (!playing || cam.S >= NEARBY || want <= base || want > 10 || (tour && tour.p < 2)) { if (was || rate !== want) { if (!tour || tour.p > 1) rate = want; showRate(); } return; }
  const before = Math.max(.2, 3 * cam.S / LS) / DAY, after = Math.max(.03, 3 * cam.S / LS) / DAY, e = GW.find(g => on[g.f] && g.t + after > t), left = e ? e.t - before - t : Infinity, old = rate;
  if (left <= 0) { rate = base; slowed = e; } else { rate = Math.min(want, Math.max(base, rate) * Math.exp(dt * 9), Math.max(base, left * 9)); if (rate < want * .5 && left * 9 < want) slowed = e; }
  if (rate !== old || was !== slowed) showRate();
}
// Distant pairs stay pairs until a merger is played. live: 'all' during "Play mergers", one event for "Play this merger", otherwise null.
let live = null, before = null;   // before: date and clock rate to go back to
const goesOff = e => live === 'all' || live === e;
function beginPlay(what) { if (!live) before = { t, rate: usual || want }; usual = null; live = what; }
function endPlay(keepRate) {
  if (!live) return; const over = t >= T1; live = tour = watch = null; if (!keepRate) rate = want = before.rate; tick(); if (t < GW[0].t - 30 || t > TLAST) t = before.t; showRate(); if (over) setPlay(true);
}
const start = () => live ? GW.reduce((m, e) => goesOff(e) ? Math.min(m, launch(e)) : m, 0) - 2 * rate : GW[0].t - 8 * want;
const dur = x => { const f = v => +v.toPrecision(v < 10 ? 2 : 3), u = (v, n) => `${f(v)} ${n}${f(v) === 1 ? '' : 's'}`; return x < .9995 ? u(x * 1000, 'millisecond') : x < 59.5 ? u(x, 'second') : x < 3570 ? u(x / 60, 'minute') : x < DAY * .99 ? u(x / 3600, 'hour') : x < YEAR * .99 ? u(x / DAY, 'day') : x < YEAR * 995 ? u(x / YEAR, 'year') : x < YEAR * 9.95e5 ? `${f(x / YEAR / 1e3)} thousand years` : x < YEAR * 9.95e8 ? `${f(x / YEAR / 1e6)} million years` : `${f(x / YEAR / 1e9)} billion years`; };

/* ---------- waves. From afar a wave is a thin bright front; near Earth it is the computed chirp at its true wavelength. ---------- */
const NR = 8, VD = 8, VR = 40, LS = 299792.458 * KM; let ripples = [], fronts = [], flying = 0;   // LS: light-second in kpc
// Leading-order chirp, then ringdown, peak 1. tau: seconds before merger.
const chirp = (e, tau) => { if (tau <= 0) return Math.exp(tau / (11.7 * e.mend)) * Math.cos(.55 * tau / e.mend); const T = tau + 60 * e.tM; return (1 + tau / (60 * e.tM)) ** -.25 * Math.cos(2 * orbPhase(e, T) - 2 * orbPhase(e, 60 * e.tM)); };
const fadeIn = tau => 1 - smooth(.05, .2, tau);   // only the last fifth of a second is drawn
const squash = y => y / (1 + y / .22);
function setRipples() {
  ripples = []; fronts = []; flying = 0; const S = cam.S, near = 1 - smooth(2.5e4 * KM, 7e4 * KM, S), ob = home(S), sx = (ob[0] - cam.x) / S, sy = (ob[1] - cam.y) / S;
  const calm = quick ? Math.max(.06, 1 / (1 + (rate / 10) ** 1.3)) : 1;   // on fast clocks many fronts overlap, so each is drawn fainter
  const pulse = e => { const s = (t - e.t) / rate; if (quick) return s < 0 ? 0 : Math.exp(-s / .3) * (1 - smooth(.8, 1.5, s)); return mix(1, s < -.3 ? 0 : s < 0 ? smooth(-.3, 0, s) : Math.exp(-s / 1.1) * (1 - smooth(4, 6, s)), still); };   // s: seconds of viewing since it reached Earth
  for (const e of GW) {
    if (!on[e.f]) continue; const off = (t - e.t) * vel * MPC, D = e.d / S, a = .065 * hk * e.h / 1e-21, ux = e.x / e.d, uy = e.y / e.d;   // off: how far the front is past Earth
    const src = live ? +goesOff(e) : smooth(VD, 20, D);   // no waves in views wide enough to show the pairs, unless played
    if (src && live && off > -e.d && off < 0) flying++;
    if (near > 0) { const tau = -off / LS, k = S / LS; if (tau - 9 * k < .2 && tau + 9 * k > -.03) ripples.push({ e, x: sx + ux * VR, y: sy + uy * VR, tau, k, A: near * squash(a), w: a * fadeIn(Math.max(0, tau)) * (tau > -.03) }); }
    if (near < 1 && src > 0) {
      const sx1 = (e.x - cam.x) / S, sy1 = (e.y - cam.y) / S;
      if (live && D > VR && Math.hypot(sx1, sy1) < 6) { const q = D + off / S; if (q > 0 && q < 9) { const f = 1 - smooth(3, 9, q); fronts.push({ x: sx1, y: sy1, rho: q, h: .2 * f / (1 + q), al: .8 * f, ns: e.c2 !== 'BH' }); } }
      const virt = D > VR, d = virt ? VR : D, o = quick && !live ? 0 : off / S, rho = d + o; if (rho <= 0 || o > 9 || (virt && o < -9)) continue;
      const f = (live ? 1 : src * pulse(e)) * (1 - smooth(d, d + clamp(.8 * d, .3, 8), rho)), h = squash(a * (virt ? 1 : (d + .25) / (rho + .25))); if (f < .02) continue;
      fronts.push({ x: virt ? sx + ux * VR : (e.x - cam.x) / S, y: virt ? sy + uy * VR : (e.y - cam.y) / S, rho, h: h * f, al: (1 - near) * f * calm * clamp(.22 + 5 * h, 0, 1), ns: e.c2 !== 'BH' });
    }
  }
  if (ripples.length > NR) ripples = ripples.sort((a, b) => Math.abs(a.tau) - Math.abs(b.tau)).slice(0, NR);
}
function height(x, y) { if (!ripples.length) return 0; let h = 0; for (const q of ripples) { const tau = q.tau + (Math.hypot(x - q.x, y - q.y) - VR) * q.k; if (tau < .2 && tau > -.06) h += q.A * chirp(q.e, tau) * fadeIn(tau); } return h; }

/* ---------- WebGL sheet ---------- */
let gl = $('gl').getContext('webgl', { antialias: false, alpha: false }); let galTex, fine, coarse, prog, wall, rib, ribN, ribBuf, rl = {}, wl = {}, loc = {}, wallBuf; const NW = 360;
const WAVE = `
uniform vec4 uR[${NR}]; uniform vec4 uA[${NR}]; uniform highp int uLive;
float wave(vec2 p,vec4 q,vec4 m){ float tau=q.z+(distance(p,q.xy)-${VR}.)*q.w; if(tau>.2||tau<-.06) return 0.;
 if(tau<=0.) return m.x*exp(tau/(11.7*m.w))*cos(.55*tau/m.w); float T0=60.*m.z;
 return m.x*pow(1.+tau/T0,-.25)*cos(2.*(pow((tau+T0)/(5.*m.y),.625)-pow(T0/(5.*m.y),.625)))*(1.-smoothstep(.05,.2,tau)); }
float height(vec2 p){ float h=0.; for(int i=0;i<${NR};i++){ if(i>=uLive) break; if(uA[i].x>0.) h+=wave(p,uR[i],uA[i]);} return h; }`;
const RX = [-.15, -.07, -.025, 0, .018], RN = 120;   // cross-section of a front, in scene units behind (-) and ahead (+) of it
const RVS = `precision highp float; attribute vec2 a; uniform vec4 uC; uniform vec3 uEye,uRt,uUp,uFw; uniform vec2 uF,uArc; varying float vX,vD; void main(){ float g=uArc.x+a.x*uArc.y, r=max(uC.z+a.y,0.); float z=uC.w*(a.y<0.?exp(a.y/.04):1.-a.y/.018);
 vec3 c=vec3(uC.xy+vec2(cos(g),sin(g))*r,z)-uEye; float d=dot(c,uFw); vX=a.y; vD=d; gl_Position=vec4(dot(c,uRt)*uF.x,dot(c,uUp)*uF.y,0.,d); }`;
const RFS = `precision highp float; varying float vX,vD; uniform vec4 uCol; uniform float uPx; void main(){ float w=uPx*vD, k=exp(-vX*vX/(w*w*1.6))+(vX<0.?.22*exp(vX/.035):0.); gl_FragColor=vec4(uCol.rgb*k*uCol.a,1.); }`;
const VS = `precision highp float; attribute vec2 a; uniform vec3 uEye,uRt,uUp,uFw; uniform vec2 uF; varying vec2 vP; ${WAVE}
void main(){ vP=a; vec3 c=vec3(a,height(a))-uEye; float d=dot(c,uFw); gl_Position=vec4(dot(c,uRt)*uF.x,dot(c,uUp)*uF.y,(d-1.)*1.,d); gl_Position.z=d*(1.-2./(1.+d)); }`;
const WVS = `precision highp float; attribute vec2 a; uniform vec3 uEye,uRt,uUp,uFw,uC; uniform vec2 uF; varying vec3 vQ; varying float vFar;
void main(){ vec2 k=vec2(cos(a.x),sin(a.x)); vQ=vec3(k,a.y*.16); vec3 c=vec3(uC.xy+k*uC.z,a.y*.16*uC.z)-uEye; float d=dot(c,uFw); vFar=dot(k,normalize(uFw.xy)); gl_Position=vec4(dot(c,uRt)*uF.x,dot(c,uUp)*uF.y,d*(1.-2./(1.+d)),d); }`;
const WFS = `precision highp float; varying vec3 vQ; varying float vFar; uniform float uA;
float hash(vec3 p){ p=fract(p*.3183+.1); p*=17.; return fract(p.x*p.y*p.z*(p.x+p.y+p.z)); }
float noise(vec3 x){ vec3 i=floor(x),f=fract(x); f=f*f*(3.-2.*f); return mix(mix(mix(hash(i),hash(i+vec3(1,0,0)),f.x),mix(hash(i+vec3(0,1,0)),hash(i+vec3(1,1,0)),f.x),f.y),mix(mix(hash(i+vec3(0,0,1)),hash(i+vec3(1,0,1)),f.x),mix(hash(i+vec3(0,1,1)),hash(i+vec3(1,1,1)),f.x),f.y),f.z); }
void main(){ float n=.5*noise(vQ*40.)+.3*noise(vQ*14.+5.)+.2*noise(vQ*80.+9.); n=clamp((n-.5)*2.6+.5,0.,1.);
 vec3 c=n<.5?mix(vec3(.10,.22,.55),vec3(.80,.82,.70),n*2.):mix(vec3(.80,.82,.70),vec3(.80,.26,.08),n*2.-1.);
 float h=vQ.z/.16; gl_FragColor=vec4(c*.8,uA*mix(.12,.85,smoothstep(-.5,.4,vFar))*(1.-smoothstep(.45,1.,h))); }`;
const GALR = 19.5, GALFS = `precision highp float; varying vec2 vP;
float hash(vec2 p){ return fract(sin(dot(p,vec2(127.1,311.7)))*43758.5453); }
float noise(vec2 p){ vec2 i=floor(p),f=fract(p); f=f*f*(3.-2.*f); return mix(mix(hash(i),hash(i+vec2(1,0)),f.x),mix(hash(i+vec2(0,1)),hash(i+vec2(1,1)),f.x),f.y); }
float fbm(vec2 p){ return .5*noise(p)+.25*noise(p*2.1+7.)+.15*noise(p*4.3+3.)+.1*noise(p*8.7); }
vec3 galaxy(vec2 k){ float r=length(k); if(r>19.) return vec3(0); float th=atan(k.y,k.x);
 float u=2.*(th-log(max(r,.5)/3.)/.225)+2.2; float n=fbm(k*.9);
 float arm=pow(.5+.5*cos(u),2.5)+.55*pow(.5+.5*cos(u+3.1416),3.5); arm*=smoothstep(2.4,4.2,r);
 vec2 b=mat2(.883,-.469,.469,.883)*k; float bar=exp(-pow(abs(b.x)/3.2,3.)-pow(abs(b.y)/.95,2.));
 float disk=exp(-r/5.2)*smoothstep(18.,11.,r); float dust=smoothstep(.42,.7,fbm(k*1.5+11.))*smoothstep(2.,5.,r);
 float clump=smoothstep(.6,.8,noise(k*3.2))*arm;
 vec3 c=vec3(.40,.52,.80)*disk*(.35+2.*arm*(.5+n))+vec3(.95,.45,.55)*clump*disk*.9;
 c+=vec3(1.,.80,.52)*(.75*bar+.8*exp(-r*r/2.2)); return c*(1.-.5*dust)*.8; }
void main(){ gl_FragColor=vec4(galaxy(vP*${GALR})*.5,1.); }`, GALVS = `attribute vec2 a; varying vec2 vP; void main(){ vP=a; gl_Position=vec4(a,0.,1.); }`;
const FS = `precision highp float; varying vec2 vP; uniform vec3 uEye; uniform vec2 uT,uSun; uniform float uS,uGal,uPx,uCmb,uHor; uniform float uRing[8]; ${WAVE}
uniform sampler2D uGalT;
void main(){ float ds=distance(vP,uSun); if(ds>uHor){ gl_FragColor=vec4(.0196,.0392,.0706,1.); return; }
 float e=.012; float h=0.; vec2 g=vec2(0.); if(uLive>0){ h=height(vP); g=vec2(height(vP+vec2(e,0))-h,height(vP+vec2(0,e))-h)/e; }
 vec3 n=normalize(vec3(-g,1.)); vec3 v=normalize(uEye-vec3(vP,h)); vec3 l=normalize(vec3(-.5,.6,.65));
 float spec=pow(max(dot(reflect(-l,n),v),0.),40.), fres=pow(1.-max(dot(n,v),0.),3.);
 float sl=clamp(dot(g,vec2(-.6,.75)),-1.,1.3);
 vec3 c=vec3(.018,.042,.072)+vec3(.02,.07,.10)*fres; c+=vec3(.07,.21,.27)*(1.-exp(-3.2*max(sl,0.)))-vec3(.012,.03,.045)*max(-sl,0.)*1.6;
 c+=vec3(.45,.65,.72)*spec*smoothstep(.02,.25,length(g))*.07; c+=vec3(.05,.22,.28)*max(h,0.)*2.2;
 float d=distance(vP,uSun), w=uPx*(1.+.4*length(vP-uEye.xy)); for(int i=0;i<8;i++) if(uRing[i]>0.) c+=vec3(.10,.17,.22)*(1.-smoothstep(0.,w*1.6,abs(d-uRing[i])))*.75;
 if(uGal>0.){ vec2 k=vP*uS+uT; if(abs(k.x)<${GALR}&&abs(k.y)<${GALR}) c+=2.*texture2D(uGalT,k/${GALR}*.5+.5).rgb*uGal*clamp(1.+sl*2.,.5,1.6); }
 float f=smoothstep(7.,2.2,length(vP)); if(ds>uCmb) c=mix(vec3(.62,.27,.09),vec3(.16,.05,.03),(ds-uCmb)/(uHor-uCmb));
 gl_FragColor=vec4(mix(vec3(.0196,.0392,.0706),c,f),1.); }`;
/* ---------- the Earth: a ray-traced ball whose top touches the sheet at the chosen detector ---------- */
const GVS = `attribute vec2 a; uniform vec3 uRt,uUp,uFw; uniform vec2 uF; varying vec3 vD; void main(){ vD=uFw+uRt*a.x/uF.x+uUp*a.y/uF.y; gl_Position=vec4(a,0.,1.); }`;
const GFS = `precision highp float; varying vec3 vD; uniform vec3 uO,uE,uN,uU,uSunD,uSoil; uniform float uRad,uKm,uAvg,uPix; uniform vec2 uOff; uniform sampler2D uLand; ${WAVE}
float hash(vec2 p){ vec3 q=fract(vec3(p.xyx)*.1031); q+=dot(q,q.yzx+33.33); return fract((q.x+q.y)*q.z); }
float noise(vec2 p){ vec2 i=floor(p),f=fract(p); f=f*f*(3.-2.*f); return mix(mix(hash(i),hash(i+vec2(1,0)),f.x),mix(hash(i+vec2(0,1)),hash(i+vec2(1,1)),f.x),f.y); }
void main(){ vec3 d=normalize(vD); float b=dot(uO,d)+d.z*uRad, cc=dot(uO,uO)+2.*uO.z*uRad, disc=b*b-cc;
 vec3 oc=uO+vec3(0,0,uRad); float miss=length(oc-b*d), px=uPix*length(uO); float halo=exp(-max(miss-uRad,0.)/(uRad*.022));
 if(b>0.) discard; if(disc<=0.){ if(uRad>40.) discard; gl_FragColor=vec4(.30,.58,.95,halo*.5*mix(.25+.75*smoothstep(-.4,.5,dot(normalize(oc-b*d),uSunD)),.8,uAvg)); return; }
 float k=cc/(-b+sqrt(disc)); vec3 p=uO+k*d, n=normalize(p+vec3(0,0,uRad)); vec3 g=uE*n.x+uN*n.y+uU*n.z;
 float lat=asin(clamp(g.z,-1.,1.)), lon=atan(g.y,g.x); float m=texture2D(uLand,vec2(lon/6.2831853+.5,.5-lat/3.14159265)).r;
 vec2 q=p.xy*uKm; float dk=length(q); float here=exp(-dk/350.)*step(0.,n.z); m=max(smoothstep(.35,.65,m),n.z>0.?exp(-dk*dk/250.):0.);
 float al=abs(lat)*57.3; vec2 w=vec2(lon*9.,lat*14.); float v=.6*noise(w)+.4*noise(w*2.7+5.);
 vec3 land=mix(vec3(.15,.27,.12),vec3(.42,.35,.21),smoothstep(.35,.7,v+.35*exp(-pow((al-24.)/9.,2.))-.1)); land=mix(land,vec3(.30,.33,.26),smoothstep(50.,66.,al)); land=mix(land,uSoil,here);
 land=mix(land,vec3(.82,.87,.90),smoothstep(66.,74.,al)*(g.z<0.?1.:smoothstep(.25,.5,v+.15)));
 float tex=0., sum=.001, wl=.06; for(int i=0;i<5;i++){ float f=smoothstep(.015,.06,wl/uKm)*(1.-smoothstep(1.2,5.,wl/uKm)); if(f>0.) tex+=f*(.65*noise(q/wl+float(i)*19.)+.35*noise(q*2.3/wl+7.)-.5); sum+=f; wl*=6.; q=mat2(.80,.60,-.60,.80)*q; }
 land*=1.+.55*tex/sum*1.7*smoothstep(600.,100.,uKm);
 vec3 col=mix(vec3(.025,.10,.20),land,m);
 float day=mix(smoothstep(-.12,.35,dot(n,uSunD)),.8,uAvg), floorL=mix(.3,.45,smoothstep(3000.,60.,uKm)); col*=mix(floorL,1.15,day);
 if(uRad>.2&&uLive>0){ vec2 s=p.xy+uOff; float e=.012,h=height(s); vec2 gr=vec2(height(s+vec2(e,0))-h,height(s+vec2(0,e))-h)/e; float sl=clamp(dot(gr,vec2(-.6,.75)),-1.,1.3), f=smoothstep(.2,1.,uRad)*step(0.,n.z)*smoothstep(150.,1500.,uKm);
  col+=f*(vec3(.07,.22,.27)*(1.-exp(-3.2*max(sl,0.)))-col*.45*max(-sl,0.)+vec3(.05,.22,.28)*max(h,0.)*2.); }
 float rim=1.-clamp(-dot(n,d),0.,1.); col+=vec3(.22,.46,.80)*pow(rim,3.)*(.15+.75*day)*(uRad>40.?.3:.8);
 float edge=uRad>40.?1.:clamp((uRad-miss)/px+.5,0.,1.); gl_FragColor=vec4(col,edge); }`;
const globe = { on: false,
  init(sh) {
    const p = this.p = gl.createProgram(), n = Math.min(4096, gl.getParameter(gl.MAX_TEXTURE_SIZE)), q = document.createElement('canvas'), x = q.getContext('2d'); this.l = {};
    gl.attachShader(p, sh(gl.VERTEX_SHADER, GVS)); gl.attachShader(p, sh(gl.FRAGMENT_SHADER, GFS)); gl.bindAttribLocation(p, 0, 'a'); gl.linkProgram(p); if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(p));
    for (const k of ['uRt', 'uUp', 'uFw', 'uF', 'uO', 'uE', 'uN', 'uU', 'uSunD', 'uSoil', 'uRad', 'uKm', 'uAvg', 'uPix', 'uOff', 'uLand', 'uLive']) this.l[k] = gl.getUniformLocation(p, k); for (const k of ['uR', 'uA']) this.l[k] = gl.getUniformLocation(p, k + '[0]');
    q.width = n; q.height = n / 2; x.fillStyle = '#000'; x.fillRect(0, 0, n, n); x.fillStyle = '#fff'; for (const r of window.LAND || []) { x.beginPath(); for (let i = 0; i < r.length; i += 2) x.lineTo((r[i] + 180) / 360 * n, (90 - r[i + 1]) / 360 * n); x.fill(); }
    this.tex = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, this.tex); gl.texImage2D(gl.TEXTURE_2D, 0, gl.LUMINANCE, gl.LUMINANCE, gl.UNSIGNED_BYTE, q); for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);
    this.b = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, this.b); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW);
  },
  draw() {
    const S = cam.S, R = EARTH.R / S, x = (EARTH.x - cam.x) / S, y = (EARTH.y - cam.y) / S, l = this.l; this.on = R * F / CAM > 5 && Math.hypot(x, y) < 12 + 2 * R; if (!this.on) return;
    const A = new Float32Array(NR * 4), B = new Float32Array(NR * 4); ripples.forEach((q, i) => { A.set([q.x, q.y, q.tau, q.k], i * 4); B.set([q.A, q.e.tC, q.e.tM, q.e.mend], i * 4); });
    gl.useProgram(this.p); gl.bindTexture(gl.TEXTURE_2D, this.tex); gl.uniform1i(l.uLive, ripples.length); gl.bindBuffer(gl.ARRAY_BUFFER, this.b); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0); gl.uniform4fv(l.uR, A); gl.uniform4fv(l.uA, B);
    gl.uniform3fv(l.uRt, rt); gl.uniform3fv(l.uUp, up); gl.uniform3fv(l.uFw, fw); gl.uniform2f(l.uF, 2 * F / W, 2 * F / H); gl.uniform3f(l.uO, eye[0] - x, eye[1] - y, eye[2]); gl.uniform2f(l.uOff, x, y);
    gl.uniform3fv(l.uE, gE); gl.uniform3fv(l.uN, gN); gl.uniform3fv(l.uU, gU); gl.uniform3fv(l.uSunD, sunDir()); gl.uniform3fv(l.uSoil, top0.soil); gl.uniform1f(l.uRad, R); gl.uniform1f(l.uKm, S / KM); gl.uniform1f(l.uAvg, playing ? smooth(.06, .2, want) : 0); gl.uniform1f(l.uPix, 1 / F);
    gl.disable(gl.DEPTH_TEST); gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.drawArrays(gl.TRIANGLES, 0, 3); gl.disable(gl.BLEND); gl.enable(gl.DEPTH_TEST); gl.useProgram(prog);
  } };
if (gl) try {
  const sh = (ty, src) => { const s = gl.createShader(ty); gl.shaderSource(s, src); gl.compileShader(s); if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(s)); return s; };
  prog = gl.createProgram(); gl.attachShader(prog, sh(gl.VERTEX_SHADER, VS)); gl.attachShader(prog, sh(gl.FRAGMENT_SHADER, FS)); gl.bindAttribLocation(prog, 0, 'a'); gl.linkProgram(prog);
  wall = gl.createProgram(); gl.attachShader(wall, sh(gl.VERTEX_SHADER, WVS)); gl.attachShader(wall, sh(gl.FRAGMENT_SHADER, WFS)); gl.bindAttribLocation(wall, 0, 'a'); gl.linkProgram(wall);
  for (const k of ['uEye', 'uRt', 'uUp', 'uFw', 'uF', 'uC', 'uA']) wl[k] = gl.getUniformLocation(wall, k);
  const wv = new Float32Array(NW * 4 + 4); for (let i = 0; i <= NW; i++) wv.set([i / NW * TAU, 0, i / NW * TAU, 1], i * 4);
  wallBuf = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, wallBuf); gl.bufferData(gl.ARRAY_BUFFER, wv, gl.STATIC_DRAW);
  rib = gl.createProgram(); gl.attachShader(rib, sh(gl.VERTEX_SHADER, RVS)); gl.attachShader(rib, sh(gl.FRAGMENT_SHADER, RFS)); gl.bindAttribLocation(rib, 0, 'a'); gl.linkProgram(rib); for (const k of ['uC', 'uEye', 'uRt', 'uUp', 'uFw', 'uF', 'uArc', 'uCol', 'uPx']) rl[k] = gl.getUniformLocation(rib, k);
  const rv = []; for (let j = 0; j < RX.length - 1; j++) for (let i = 0; i <= RN; i++) { const u = i / RN * 2 - 1; if (i === 0) rv.push(u, RX[j]); rv.push(u, RX[j], u, RX[j + 1]); if (i === RN) rv.push(u, RX[j + 1]); }
  ribN = rv.length / 2; ribBuf = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, ribBuf); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(rv), gl.STATIC_DRAW);
  globe.init(sh);
  gl.useProgram(prog);
  if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(prog));
  for (const k of ['uR', 'uA', 'uRing']) loc[k] = gl.getUniformLocation(prog, k + '[0]');
  for (const k of ['uEye', 'uRt', 'uUp', 'uFw', 'uF', 'uT', 'uSun', 'uS', 'uGal', 'uPx', 'uCmb', 'uHor', 'uGalT', 'uLive']) loc[k] = gl.getUniformLocation(prog, k);
  // Two grids for the water: a fine one for when waves bend it, and a coarse one for when it is flat.
  const grid = N => { const v = new Float32Array(N * N * 2), ix = new Uint16Array((N - 1) * (N - 1) * 6), g = i => { const u = i / (N - 1) * 2 - 1; return 7.2 * Math.sign(u) * Math.abs(u) ** 1.35; }, m = { n: ix.length, v: gl.createBuffer(), i: gl.createBuffer() };
    for (let j = 0, k = 0; j < N; j++) for (let i = 0; i < N; i++) { v[k++] = g(i); v[k++] = g(j); }
    for (let j = 0, k = 0; j < N - 1; j++) for (let i = 0; i < N - 1; i++) { const a = j * N + i; ix.set([a, a + 1, a + N, a + 1, a + N + 1, a + N], k); k += 6; }
    gl.bindBuffer(gl.ARRAY_BUFFER, m.v); gl.bufferData(gl.ARRAY_BUFFER, v, gl.STATIC_DRAW); gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, m.i); gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, ix, gl.STATIC_DRAW); return m; };
  fine = grid(250); coarse = grid(48);
  gl.enableVertexAttribArray(0); paintGalaxy(sh); gl.enable(gl.DEPTH_TEST);
} catch (err) { console.warn('3D layer off:', err); gl = null; }   // the map still works without it
$('gl').addEventListener('webglcontextlost', () => location.reload());
const ringAt = () => cam.S < .3 * AU ? [EARTH.x, EARTH.y] : [0, 0];   // distance rings: around the detector up close, around the Sun otherwise
const rings = () => { const o = [], S = cam.S, u = S < .3 * AU ? KM : S < 5e-5 ? AU : 1; for (let n = Math.floor(Math.log10(S / u)) - 1; n < 9; n++) for (const m of S > 5e5 ? [1, 5] : [1, 2, 5]) { const d = m * 10 ** n * u; if (d > .18 * S && d < 4.5 * S && d <= 1e7) o.push(d); } return o.slice(0, 8); };
function paintGalaxy(sh) {   // the spiral costs dozens of noise lookups per pixel, so it is computed once into a texture
  const p = gl.createProgram(), n = 2048, fb = gl.createFramebuffer(), b = gl.createBuffer(); gl.attachShader(p, sh(gl.VERTEX_SHADER, GALVS)); gl.attachShader(p, sh(gl.FRAGMENT_SHADER, GALFS)); gl.bindAttribLocation(p, 0, 'a'); gl.linkProgram(p); gl.useProgram(p);
  galTex = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, galTex); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, n, n, 0, gl.RGBA, gl.UNSIGNED_BYTE, null); for (const [k, v] of [[gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);
  gl.bindFramebuffer(gl.FRAMEBUFFER, fb); gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, galTex, 0); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0); gl.viewport(0, 0, n, n); gl.drawArrays(gl.TRIANGLES, 0, 3);
  gl.bindFramebuffer(gl.FRAMEBUFFER, null); gl.deleteFramebuffer(fb); gl.deleteProgram(p); gl.bindTexture(gl.TEXTURE_2D, galTex); gl.generateMipmap(gl.TEXTURE_2D); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR_MIPMAP_LINEAR); gl.useProgram(prog);
}
function drawFronts() {
  if (!fronts.length) return; gl.useProgram(rib); gl.bindBuffer(gl.ARRAY_BUFFER, ribBuf); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0); gl.disable(gl.DEPTH_TEST); gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE);
  gl.uniform3fv(rl.uEye, eye); gl.uniform3fv(rl.uRt, rt); gl.uniform3fv(rl.uUp, up); gl.uniform3fv(rl.uFw, fw); gl.uniform2f(rl.uF, 2 * F / W, 2 * F / H); gl.uniform1f(rl.uPx, 1 / F);
  const dim = 1 / (1 + (fronts.length / 90) ** 1.2);
  for (const q of fronts) { const d = Math.hypot(q.x, q.y); if (d - q.rho > 9 || q.rho - d > 9) continue; gl.uniform4f(rl.uC, q.x, q.y, q.rho, q.h); gl.uniform2f(rl.uArc, Math.atan2(-q.y, -q.x), d > 9 ? Math.asin(9 / d) : Math.PI); if (q.ns) gl.uniform4f(rl.uCol, 1, .66, .3, q.al * dim); else gl.uniform4f(rl.uCol, .42, .82, 1, q.al * dim); gl.drawArrays(gl.TRIANGLE_STRIP, 0, ribN); }
  gl.disable(gl.BLEND); gl.enable(gl.DEPTH_TEST); gl.useProgram(prog);
}
function drawSheet(rs) {
  if (!gl) { globe.on = EARTH.R / cam.S * F / CAM > 5; return; } const R = new Float32Array(NR * 4), A = new Float32Array(NR * 4), G = new Float32Array(8), S = cam.S;
  ripples.forEach((q, i) => { R.set([q.x, q.y, q.tau, q.k], i * 4); A.set([q.A, q.e.tC, q.e.tM, q.e.mend], i * 4); }); if (S > 6e4 * KM) rs.forEach((d, i) => { G[i] = d / S; });
  gl.viewport(0, 0, gl.drawingBufferWidth, gl.drawingBufferHeight); gl.clearColor(.0196, .0392, .0706, 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
  gl.uniform4fv(loc.uR, R); gl.uniform4fv(loc.uA, A); gl.uniform1fv(loc.uRing, G);
  gl.uniform3fv(loc.uEye, eye); gl.uniform3fv(loc.uRt, rt); gl.uniform3fv(loc.uUp, up); gl.uniform3fv(loc.uFw, fw); gl.uniform2f(loc.uF, 2 * F / W, 2 * F / H);
  const rc = ringAt(); gl.uniform2f(loc.uT, cam.x - R0, cam.y); gl.uniform2f(loc.uSun, (rc[0] - cam.x) / S, (rc[1] - cam.y) / S); gl.uniform1f(loc.uS, S); gl.uniform1f(loc.uGal, !disk.checked ? 0 : (1 - smooth(600, 1500, S)) * smooth(.002, .04, S) * mix(.28, 1, smooth(.3, 9, S))); gl.uniform1f(loc.uPx, 1 / F); gl.uniform1f(loc.uCmb, S < 1e5 ? 1e9 : CMBR / S); gl.uniform1f(loc.uHor, S < 1e5 ? 2e9 : HOR / S);
  gl.uniform1i(loc.uLive, ripples.length); gl.bindTexture(gl.TEXTURE_2D, galTex); gl.uniform1i(loc.uGalT, 0);
  const m = ripples.length ? fine : coarse; gl.bindBuffer(gl.ARRAY_BUFFER, m.v); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0); gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, m.i); gl.drawElements(gl.TRIANGLES, m.n, gl.UNSIGNED_SHORT, 0);
  drawFronts(); globe.draw(); const al = smooth(2.2e6, 6e6, S); if (al < .01) return;       // the CMB: a curtain standing at the surface of last scattering
  gl.useProgram(wall); gl.bindBuffer(gl.ARRAY_BUFFER, wallBuf); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
  gl.uniform3fv(wl.uEye, eye); gl.uniform3fv(wl.uRt, rt); gl.uniform3fv(wl.uUp, up); gl.uniform3fv(wl.uFw, fw); gl.uniform2f(wl.uF, 2 * F / W, 2 * F / H);
  gl.uniform3f(wl.uC, -cam.x / S, -cam.y / S, CMBR / S); gl.uniform1f(wl.uA, al);
  gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); gl.depthMask(false); gl.drawArrays(gl.TRIANGLE_STRIP, 0, NW * 2 + 2); gl.depthMask(true); gl.disable(gl.BLEND); gl.useProgram(prog);
}

/* ---------- glyphs ---------- */
const c = $('ov').getContext('2d');
function body(x, y, r, bh, col) {
  c.beginPath(); c.arc(x, y, Math.max(r, bh ? 1.6 : 1.2), 0, TAU);
  if (bh) { c.fillStyle = '#000'; c.fill(); c.lineWidth = clamp(r * .2, 1.3, 3); c.strokeStyle = col; c.stroke(); } else { c.fillStyle = col; c.fill(); }
}
// offset (a,b) in px within the sheet plane -> screen px
const tilt = (a, b) => [a * rt[0] + b * rt[1], -(a * up[0] + b * up[1])];
function kepler(M, e) { let E = M + e * Math.sin(M); for (let i = 0; i < 6; i++) E -= (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E)); return E; }
function hit(o, x, y, r) { hits.push({ o, x, y, r: Math.max(r, 9) }); }
const seen = (x, y, m) => x > -m && y > -m && x < W + m && y < H + m;
const label = (s, x, y, col = '#a9bdca', al = 'left') => { c.textAlign = al; c.lineWidth = 3; c.strokeStyle = 'rgba(4,9,16,.75)'; c.strokeText(s, x, y); c.fillStyle = col; c.fillText(s, x, y); };

// Anything turning too fast to follow is smeared along its true orbit. smearing: 0 just past that limit, 1 (an even ring) ten thousand times faster.
const smearing = speed => clamp(Math.log10(speed / FAST) / 4, 0, 1), spinAt = () => performance.now() / 1000 * TAU * 1.3;
const ringPath = (at, n = 48) => { c.beginPath(); for (let i = 0; i < n; i++) { const u = at(i / n * TAU); if (i) c.lineTo(u[0], u[1]); else c.moveTo(u[0], u[1]); } c.closePath(); };
// Comet tail of angular length len behind the body at phase a0, fading smoothly. (x, y): center of the orbit on screen.
function trail(at, x, y, a0, len, w, al, col) {
  const u = at(a0), v = at(a0 - .05), h = Math.atan2(u[1] - y, u[0] - x), back = Math.sin(Math.atan2(v[1] - y, v[0] - x) - h) > 0, g = c.createConicGradient(h, x, y), k = len / TAU;
  for (const [p, o] of [[0, 'ff'], [.35, '73'], [.7, '22'], [1, '00']]) g.addColorStop(back ? p * k : 1 - p * k, col + o); if (k < 1) g.addColorStop(back ? 1 : 0, col + '00');
  const ss = c.strokeStyle; c.strokeStyle = g; c.globalAlpha = al; c.lineWidth = w; ringPath(at); c.stroke(); c.strokeStyle = ss;
}
function band(at, w, al, n) { c.globalAlpha = al; c.lineWidth = w; ringPath(at, n); c.stroke(); }
function blur(at, col, w, speed) {
  const ga = c.globalAlpha, f = smearing(speed), a0 = spinAt(); c.strokeStyle = col;
  band(at, w * mix(1, 5, f), ga * .13 * f); band(at, w * mix(1, 2.6, f), ga * mix(.1, .22, f)); band(at, w, ga * mix(.2, .4, f));
  if (f < 1) { let x = 0, y = 0; for (let i = 0; i < 4; i++) { const u = at(i * TAU / 4); x += u[0] / 4; y += u[1] / 4; } trail(at, x, y, a0, mix(1.6, TAU * .97, f), w * mix(1.3, 2, f), ga * (1 - f), col); } c.globalAlpha = ga;
}
// Two bodies orbiting too fast to follow, each smeared along its own path around the center of mass. m2: mass fraction of the second; A, B: [radius, is a black hole, color].
function smear(at, x, y, m2, A, B, speed) {
  const ga = c.globalAlpha, f = smearing(speed), a0 = spinAt(), far = at(Math.PI), size = Math.hypot(far[0], far[1]);
  const parts = [[A, -m2], [B, 1 - m2]].map(([b, k]) => ({ r: Math.max(b[0], 1.2), bh: b[1], col: b[2], still: size * Math.abs(k) < b[0] * .4, pos: g => { const u = at(g); return [x + u[0] * k, y + u[1] * k]; } }));
  for (const p of parts) if (!p.still) { c.strokeStyle = p.col; if (p.r < 5) { band(p.pos, 2 * p.r, ga * mix(.05, .22, f), 20); band(p.pos, p.r, ga * mix(.05, .22, f), 20); } else for (const k of [2, 1.65, 1.3, .95, .6]) band(p.pos, k * p.r, ga * mix(.02, .1, f)); if (f < .95) trail(p.pos, x, y, a0, mix(1.6, TAU * .97, f), 2 * p.r, ga * mix(.5, .12, f), p.col); }
  for (const p of parts) { const u = p.still ? [x, y] : p.pos(a0); c.globalAlpha = ga * (p.still ? 1 : mix(1, .3, f)); body(u[0], u[1], p.r, p.bh, p.col); }
  c.globalAlpha = ga;
}
// Brightness of a pulsar now: one flash per real rotation, or -1 if it spins too fast to see individual pulses.
function pulse(P0, seed) {
  const f = rate * DAY / P0; if (f > 6) return -1; const p = (((t * DAY / P0 + seed) % 1) + 1) % 1;   // p: rotations since the last pulse
  return Math.exp(-p / Math.max(f * .09, .025));
}
function beacon(x, y, r, P0, col, seed) {
  const b = pulse(P0, seed), ga = c.globalAlpha, R = r * 2.5 + 9;
  if (b < 0) { if (cam.S < 6) blur(a => [x + (r + 3.5) * Math.cos(a), y + (r + 3.5) * Math.sin(a)], '#ffffff', 1, rate * DAY / P0); return; }
  if (b < .03) return; const g = c.createRadialGradient(x, y, 0, x, y, R); g.addColorStop(0, '#ffffff'); g.addColorStop(.3, col + 'cc'); g.addColorStop(1, col + '00'); c.globalAlpha = ga * b; c.fillStyle = g; c.beginPath(); c.arc(x, y, R, 0, TAU); c.fill(); c.globalAlpha = ga;
}
function eht(x, y, R) {   // shaded ring after the Event Horizon Telescope images
  const g = c.createRadialGradient(x, y, R * .7, x, y, R * 2.2), l = c.createLinearGradient(x, y - R, x, y + R); g.addColorStop(0, 'rgba(255,150,60,.75)'); g.addColorStop(1, 'rgba(255,110,30,0)'); l.addColorStop(0, '#c4541a'); l.addColorStop(1, '#ffe2a0');
  c.fillStyle = g; c.beginPath(); c.arc(x, y, R * 2.2, 0, TAU); c.fill(); c.beginPath(); c.arc(x, y, R, 0, TAU); c.fillStyle = '#000'; c.fill(); c.strokeStyle = l; c.lineWidth = R * .38; c.stroke();
}
function drawEM(zf, pk) {
  if (cam.S < 2e-3) { PS.fill(-99); return; } const S = cam.S, aIn = 1 - smooth(120, 450, S), aOut = 1 - smooth(2500, 9000, S);
  for (const o of EM) {
    if (o.smbh && o.far) continue; const al = o.smbh ? 1 - smooth(120, 450, S) : o.far ? aOut : aIn; if (al < .02 || !on[o.f]) continue;
    world(o.x, o.y, o.z); if (!P.ok || !seen(P.x, P.y, 60)) continue;
    const x = P.x, y = P.y, z = o.z / S; c.globalAlpha = al * (o.s === 'candidate' ? .6 : 1);
    if (Math.abs(z) > .03) { world(o.x, o.y, 0); c.strokeStyle = 'rgba(150,180,200,.22)'; c.lineWidth = 1; c.beginPath(); c.moveTo(x, y); c.lineTo(P.x, P.y); c.stroke(); }
    if (o.smbh) { eht(x, y, 9 * clamp((S / 18) ** -.1, .8, 1.6)); label(o.n, x + 15, y - 9, '#ffd9ae'); hit(o, x, y, 12); continue; }
    const r = km(o.m || 8, o.k) * pk; let X = x, Y = y;
    let done = false; if (o.P) {
      const sep = o.sep * zf + r * .6, e = o.e, q = o.m2 / o.M, rev = rate / o.P, w0 = Math.cos(o.hue), w1 = Math.sin(o.hue);
      const at = E => { const a = Math.cos(E) - e, b = Math.sqrt(1 - e * e) * Math.sin(E); return tilt(sep * (a * w0 - b * w1), sep * (a * w1 + b * w0)); };
      const mate = o.pair || stars.checked;
      const fast = rev > FAST && playing, f1 = 1 - q;
      done = mate && fast; if (done) smear(at, x, y, q, [r, o.k === 'BH', o.cand && o.k === 'BH' ? '#7d90a0' : o.col], o.pair ? [12 * pk, false, o.col] : [Math.max(1, o.star[2] * zf * .5), false, o.star[1]], rev);
      else if (mate && sep > 7) { c.beginPath(); for (let i = 0; i <= 32; i++) { const u = at(i / 32 * TAU); c.lineTo(x + u[0] * f1, y + u[1] * f1); } c.strokeStyle = o.star[1]; const ga = c.globalAlpha; c.globalAlpha = ga * .2; c.lineWidth = .8; c.stroke(); c.globalAlpha = ga; }
      const u = at(kepler(((t / o.P + o.ph) % 1) * TAU, e)), sx = x + u[0] * (1 - q), sy = y + u[1] * (1 - q); if (!fast) { X = x - u[0] * q; Y = y - u[1] * q; }
      if (mate && !fast) { if (o.pair) { body(sx, sy, 12 * pk, false, o.col); if (o.pair.sp && S < 60) beacon(sx, sy, 12 * pk, o.pair.sp, o.col, .4); } else { c.beginPath(); c.arc(sx, sy, Math.max(1, o.star[2] * zf * .5), 0, TAU); c.fillStyle = o.star[1]; const ga = c.globalAlpha; c.globalAlpha = ga * .7; c.fill(); c.globalAlpha = ga; } }
    }
    if (S < 4 && !done) {  // halo, so compact objects read against the disk
      const R = r * 2.6 + 5, g = c.createRadialGradient(X, Y, r * .8, X, Y, R); g.addColorStop(0, o.col + 'aa'); g.addColorStop(1, o.col + '00'); c.fillStyle = g; c.beginPath(); c.arc(X, Y, R, 0, TAU); c.fill();
    }
    if (!done) body(X, Y, r, o.k === 'BH', o.cand && o.k === 'BH' ? '#7d90a0' : o.col); if (o.sp && S < 60) beacon(X, Y, r, o.sp, o.col, o.hue); hit(o, x, y, r + 4);
    if (S < .45 && o.d < 40 && !o.cand) { c.globalAlpha *= .85; label(o.n, x + r + o.sep * zf * .6 + 5, y + 4); }
  }
  if (on.psr && aIn > .02) {
    c.globalAlpha = aIn * .62; c.fillStyle = '#b9c789'; const s = clamp(1.1 * zf, 1, 2.2), orb = S < 3 && stars.checked;
    for (let i = 0; i < PSR.length; i += tier > 1 ? 2 : 1) {
      const q = PSR[i], x = (q[1] - cam.x) / S; if (x > 8 || x < -8) { PS[2 * i] = -99; continue; } proj(x, (q[2] - cam.y) / S, q[3] / S); if (!P.ok || !seen(P.x, P.y, 5)) { PS[2 * i] = -99; continue; }
      PS[2 * i] = P.x; PS[2 * i + 1] = P.y; const b = q[4] ? pulse(q[4], i * .618) : 0;
      if (b > .05) { const R = s * (1 + 2.2 * b); c.globalAlpha = aIn * (.4 + .6 * b); c.fillStyle = '#f7ffd2'; c.fillRect(P.x - R / 2, P.y - R / 2, R, R); c.fillStyle = '#b9c789'; c.globalAlpha = aIn * .62; }
      else { if (b >= 0 && q[4]) { c.globalAlpha = aIn * .3; c.fillRect(P.x - s / 2, P.y - s / 2, s, s); c.globalAlpha = aIn * .62; } else c.fillRect(P.x - s / 2, P.y - s / 2, s, s); }
      if (b < 0 && S < .6) { const a = performance.now() / 160 + i, d = s + 2; c.globalAlpha = aIn * .5; c.fillRect(P.x + d * Math.cos(a) - .6, P.y + d * Math.sin(a) - .6, 1.2, 1.2); c.fillRect(P.x - d * Math.cos(a) - .6, P.y - d * Math.sin(a) - .6, 1.2, 1.2); c.globalAlpha = aIn * .62; }
      if (orb && q[5]) { const a = TAU * (t / q[5] % 1) + i, w = 4.5 * zf; if (rate / q[5] > FAST && playing) continue; const u = tilt(w * Math.cos(a), w * Math.sin(a)); c.fillRect(P.x + u[0] - .7, P.y + u[1] - .7, 1.4, 1.4); }
    }
  }
  c.globalAlpha = 1;
}
const CALM = 10;   // pairs that are not being played circle as they did ten seconds before merging
function drawGW(pk) {
  const al = 1, close = cam.S < 2e4, near = 1 - smooth(1.5e5, 6e5, cam.S), labs = [], now = performance.now(), vast = live === 'all' && rate > GYR / 1e4; if (cam.S < 100) return;
  for (const e of GW) {
    if (!on[e.f] || (close && Math.hypot(e.x - cam.x, e.y - cam.y) > 8 * cam.S)) continue; world(e.x, e.y, 0); if (!P.ok || !seen(P.x, P.y, 60)) continue;
    const x = P.x, y = P.y, on1 = goesOff(e), tau = on1 ? (launch(e) - t) / rate : 1e9;   // tau: seconds of viewing until it merges
    if (tau > 0) e.w = 0; else if (!e.w) e.w = now; const since = vast ? (now - e.w) / 1000 : -tau;
    // Far out, only mergers about to happen or just past are drawn in full; the rest are dots.
    const foc = e === sel ? 1 : Math.max(near, tau > 0 ? 1 - smooth(2.5, 7, tau) : 1 - smooth(vast ? .3 : 1.5, vast ? 1.2 : 4.5, since));
    if (foc < 1) { c.globalAlpha = al * (1 - foc) * (tau > 0 ? .5 : .2); c.fillStyle = e.c2 === 'BH' ? COL.gwbh : COL.gwns; c.beginPath(); c.arc(x, y, 1.3, 0, TAU); c.fill(); hit(e, x, y, 0); if (foc < .02) continue; }
    const cl = 1 - smooth(Math.log(.02 * e.d), Math.log(.2 * e.d), Math.log(cam.S)), pf = Math.exp(mix(Math.log(pk * clamp(P.s * CAM / F, .6, 1.5) * mix(.3, 1, foc) * (vast ? .55 : 1)), Math.log(62 / e.kmR), cl)), r1 = km(e.m1, e.c1) * pf, r2 = km(e.m2, e.c2) * pf, c1 = e.c1 === 'BH' ? COL.gwbh : COL.gwns, c2 = e.c2 === 'BH' ? COL.gwbh : COL.gwns, af = al * foc * (vast && tau > 0 ? .6 : 1);
    if (tau > 0) {
      const ts = on1 ? tau * rate * DAY : CALM, sq = orbSep(e, ts) / e.kmR, a = (r1 + r2) * (.75 + .35 * Math.log(Math.max(1, sq))), fr = orbFreq(e, ts) * rate * DAY, q = e.m2 / e.M; c.globalAlpha = af;
      if (vast) {   // hundreds at once: just the two smeared rings
        const sp = Math.sin(cam.pitch); for (const [k, w, col] of [[a * q, r1, c1], [a * (1 - q), r2, c2]]) { c.strokeStyle = col; c.lineWidth = Math.max(1.2, 1.7 * w); c.globalAlpha = af * .55; c.beginPath(); c.ellipse(x, y, k, k * sp, 0, 0, TAU); c.stroke(); }
      } else if (fr > FAST && playing) {   // separation log-compressed; orbit far too fast to follow
        smear(g => tilt(a * Math.cos(g), a * Math.sin(g)), x, y, q, [r1, e.c1 === 'BH', c1], [r2, e.c2 === 'BH', c2], fr);
      } else {
        const ph = e.ph - TAU * (on1 ? orbPhase(e, ts) / TAU % 1 : -(orbFreq(e, CALM) * t * DAY) % 1), u = tilt(a * Math.cos(ph), a * Math.sin(ph));
        body(x - u[0] * q, y - u[1] * q, r1, e.c1 === 'BH', c1); body(x + u[0] * (1 - q), y + u[1] * (1 - q), r2, e.c2 === 'BH', c2);
      }
      hit(e, x, y, a);
    } else {
      const R = km(e.mf || e.M, 'BH') * pf, glow = Math.exp(-since / (vast ? .35 : 1.2)), gr = vast ? 16 : 46;
      if (glow > .02) { const g = c.createRadialGradient(x, y, R, x, y, R * (vast ? 1.3 : 2) + gr * glow); g.addColorStop(0, `rgba(215,245,255,${.75 * glow})`); g.addColorStop(1, 'rgba(120,210,255,0)'); c.globalAlpha = al; c.fillStyle = g; c.beginPath(); c.arc(x, y, R * 2 + gr, 0, TAU); c.fill(); }
      c.globalAlpha = af * mix(mix(.26, .9, cl), 1, glow); if (glow > .05 || cl > .5) body(x, y, R, true, '#8adcff'); else { c.beginPath(); c.arc(x, y, Math.max(R, 1.6), 0, TAU); c.lineWidth = 1; c.strokeStyle = e.m1 < 3 ? COL.gwns : '#8adcff'; c.stroke(); } hit(e, x, y, R);
    }
    if ((tau < 2 && tau > -3 && !vast) || cl > .6) labs.push([Math.abs(tau), e.n + (cl > .6 && tau < -1 ? ', merged' : ''), x + mix(12 + r1, 78, cl), y - mix(8 + r1 * .5, 48, cl)]);
  }
  c.globalAlpha = al; labs.sort((a, b) => a[0] - b[0]).slice(0, 3).forEach((l, i, a) => { if (!a.slice(0, i).some(m => Math.abs(m[2] - l[2]) < 150 && Math.abs(m[3] - l[3]) < 16)) label(l[1], l[2], l[3], '#d9f1fb'); });
  c.globalAlpha = 1;
}
// Cartoon galaxies, painted once each. Disks lie in the sheet, ellipticals are drawn as round glows.
const SPR = new Map();
function sprite(n, ty) {
  if (SPR.has(n)) return SPR.get(n); const N = 384, q = document.createElement('canvas'), x = q.getContext('2d'), h = N / 2; q.width = q.height = N; let sd = 7; for (const ch of n) sd = (sd * 31 + ch.charCodeAt(0)) % 2147483647;
  const rnd = () => (sd = sd * 16807 % 2147483647) / 2147483647, gs = () => (rnd() + rnd() + rnd() - 1.5) * 1.15, glow = (r, sy, st) => { const g = x.createRadialGradient(0, 0, 0, 0, 0, r); st.forEach(([p, k]) => g.addColorStop(p, k)); x.save(); x.scale(1, sy); x.fillStyle = g; x.beginPath(); x.arc(0, 0, r, 0, TAU); x.fill(); x.restore(); };
  const dot = (a, b, r, k, al) => { x.globalAlpha = al; x.fillStyle = k; x.beginPath(); x.arc(a, b, r, 0, TAU); x.fill(); x.globalAlpha = 1; };
  x.translate(h, h); x.rotate(rnd() * TAU); x.globalCompositeOperation = 'lighter'; const k = ty[0];
  if (k === 's' || k === 'b') {
    glow(h * .95, 1, [[0, 'rgba(150,170,230,.45)'], [.5, 'rgba(80,105,180,.22)'], [1, 'rgba(60,80,150,0)']]); const arms = k === 'b' ? 2 : 2 + (rnd() > .5 ? 2 : 0), tw = 3.6 + rnd() * 1.6, r0 = k === 'b' ? .3 : .12;
    for (let i = 0; i < 4200; i++) { const u = rnd() ** .8, th = (i % arms) / arms * TAU + tw * Math.log(1 + 2.2 * u), R = h * (r0 + (.9 - r0) * u), w = h * (.03 + .05 * u), v = rnd(); dot(R * Math.cos(th) + gs() * w, R * Math.sin(th) + gs() * w, i % 9 ? .5 + rnd() * 1.2 : 5 + 9 * rnd(), v < .1 ? '#ff8fa8' : v < .3 ? '#ffe6bd' : '#9db9ff', (i % 9 ? .5 - .3 * u : .09)); }
    if (k === 'b') glow(h * .36, .26, [[0, 'rgba(255,224,170,.95)'], [.6, 'rgba(255,200,130,.5)'], [1, 'rgba(255,190,120,0)']]); glow(h * .24, 1, [[0, 'rgba(255,240,210,1)'], [.35, 'rgba(255,215,150,.6)'], [1, 'rgba(255,190,120,0)']]);
  } else if (k === 'l') {
    glow(h * .92, 1, [[0, 'rgba(255,232,190,.5)'], [.55, 'rgba(240,205,150,.35)'], [1, 'rgba(200,160,110,0)']]); glow(h * .5, 1, [[0, 'rgba(255,244,220,1)'], [.3, 'rgba(255,224,170,.6)'], [1, 'rgba(255,205,140,0)']]);
    x.globalCompositeOperation = 'source-over'; for (const [rr, w, a] of [[.74, .07, .5], [.68, .035, .35]]) { x.strokeStyle = `rgba(46,26,16,${a})`; x.lineWidth = h * w; x.beginPath(); x.arc(0, 0, h * rr, 0, TAU); x.stroke(); }
  } else if (k === 'i') { for (let i = 0; i < 9; i++) { const a = gs() * h * .4, b = gs() * h * .25; x.save(); x.translate(a, b); glow(h * (.2 + .25 * rnd()), 1, [[0, rnd() < .3 ? 'rgba(255,150,170,.5)' : 'rgba(170,195,255,.5)'], [1, 'rgba(110,140,230,0)']]); x.restore(); } for (let i = 0; i < 350; i++) dot(gs() * h * .5, gs() * h * .32, .6 + rnd() * 1.5, rnd() < .25 ? '#ffd9b0' : '#b9ceff', .5); }
  else {
    glow(h * .96, .8, [[0, 'rgba(255,238,205,.95)'], [.08, 'rgba(255,226,178,.7)'], [.3, 'rgba(236,190,135,.32)'], [.65, 'rgba(190,140,95,.12)'], [1, 'rgba(150,110,80,0)']]);
    for (let i = 0; i < 70; i++) { const a = rnd() * TAU, R = h * .9 * rnd() ** .7; dot(R * Math.cos(a), R * .8 * Math.sin(a), .5 + rnd() * .8, '#fff0d0', .35); }   // globular clusters
    if (k === 'd') { x.globalCompositeOperation = 'source-over'; for (let i = 0; i < 260; i++) { const u = gs() * .55; dot(u * h, gs() * h * .045 + Math.sin(u * 5) * h * .05, h * (.015 + .03 * rnd()), '#24130c', .3); } }
    if (k === 'q') glow(h * .5, 1, [[0, 'rgba(255,255,255,1)'], [.15, 'rgba(190,220,255,.85)'], [.5, 'rgba(120,170,255,.25)'], [1, 'rgba(90,140,255,0)']]);
  }
  SPR.set(n, q); return q;
}
const DRAWN = { LMC: 'i', SMC: 'i', 'IC 10': 'i', M33: 's', 'NGC 300': 's', 'Milky Way': 'b' };
function drawGalaxies() {
  const S = cam.S, used = [], near = [];
  const one = (n, ty, x, y, r, al, min, o) => {
    if (al < .02) return; world(x, y, 0); if (!P.ok || !seen(P.x, P.y, 80 + r / S * P.s)) return; const px = P.x, py = P.y, R0 = r / S * P.s, R = Math.max(min, R0), flatOne = /[sbli]/.test(ty[0]), big = 1 - .6 * smooth(1500, 9000, R);
    if (ty[1]) {   // jets, drawn twice as long as the galaxy
      const a = (n.length * 2.4) % TAU, u = tilt(Math.cos(a), Math.sin(a)), L = 2.1 * R; for (const sgn of [1, -1]) { const ex = px + u[0] * L * sgn, ey = py + u[1] * L * sgn, g = c.createLinearGradient(px, py, ex, ey); g.addColorStop(0, 'rgba(190,225,255,.9)'); g.addColorStop(.6, 'rgba(130,180,255,.45)'); g.addColorStop(1, 'rgba(110,150,255,0)'); c.globalAlpha = al * big; c.strokeStyle = g; c.lineWidth = clamp(R * .022, 1, 6); c.beginPath(); c.moveTo(px, py); c.lineTo(ex, ey); c.stroke();
        if (R > 14) { const q = c.createRadialGradient(ex, ey, 0, ex, ey, R * .5); q.addColorStop(0, 'rgba(150,185,255,.4)'); q.addColorStop(1, 'rgba(110,150,255,0)'); c.fillStyle = q; c.beginPath(); c.arc(ex, ey, R * .5, 0, TAU); c.fill(); } }
    }
    c.save(); c.globalAlpha = al * big; if (flatOne) c.transform(rt[0], -up[0], rt[1], -up[1], px, py); else c.translate(px, py); if (R < 9000) c.drawImage(sprite(n, ty), -R, -R, 2 * R, 2 * R); c.restore(); c.globalAlpha = al;
    let ly = py + R * (flatOne ? Math.max(.3, Math.sin(cam.pitch)) : .8) + 13;
    if (o) { const q = Math.min(R * .34, 7 + 1.3 * Math.log10(o.m / 1e6)); if (q > 2.2) eht(px, py, q); else { c.fillStyle = '#ffb15c'; c.beginPath(); c.arc(px, py, 1.6, 0, TAU); c.fill(); } hit(o, px, py, Math.max(q, 7)); if (R > 260) ly = py + q * 2.4 + 14; }
    if (o === sel && o || !used.some(u => Math.abs(u[0] - px) < (u[2] + n.length) * 3.6 && Math.abs(u[1] - ly) < 14)) { label(n, px, ly, o ? '#ffd9ae' : '#c4d4de', 'center'); used.push([px, ly, n.length]); } c.globalAlpha = 1;
  };
  one('Milky Way', 'b', R0, 0, 16, smooth(200, 700, S) * (1 - .5 * smooth(1e5, 1e6, S)), 9);
  if (on.smbh && S > .005) for (const o of EM) if (o.smbh && o.far) { const al = 1 - smooth(9 * o.d, 25 * o.d, S); if (al > .02 && Math.hypot(o.x - cam.x, o.y - cam.y) < 9 * S + o.r) one(o.n, o.ty, o.x, o.y, o.r, al, 7, o); }
  const a = smooth(25, 90, S) * (1 - smooth(1e4, 3e4, S)); for (const g of GAL) if (DRAWN[g.n]) one(g.n, DRAWN[g.n], g.q[0], g.q[1], g.r, a, 5);
}
function ball(b, x, y, r, lx0, ly0) {   // a planet lit from the Sun's side
  if (r < 3.5) { c.fillStyle = b.col; c.beginPath(); c.arc(x, y, r, 0, TAU); c.fill(); return; }
  const ring = (a0, a1) => { const q = Math.max(.3, Math.sin(cam.pitch)) * .5; c.strokeStyle = 'rgba(226,204,150,.6)'; for (const [k, w] of [[1.42, .3], [1.85, .42], [2.16, .14]]) { c.lineWidth = r * w * .75; c.beginPath(); c.ellipse(x, y, r * k, r * k * q, -.2, a0, a1); c.stroke(); } };
  if (b.n === 'Saturn') ring(Math.PI, TAU); c.save(); c.beginPath(); c.arc(x, y, r, 0, TAU); c.clip(); c.fillStyle = b.col; c.fillRect(x - r, y - r, 2 * r, 2 * r);
  if (b.n === 'Jupiter') { c.fillStyle = 'rgba(140,80,45,.4)'; for (const [k, h] of [[-.62, .1], [-.32, .17], [.12, .2], [.48, .1], [.7, .07]]) c.fillRect(x - r, y + k * r, 2 * r, h * r); c.fillStyle = '#b5573a'; c.beginPath(); c.ellipse(x + .35 * r, y + .36 * r, .17 * r, .1 * r, 0, 0, TAU); c.fill(); }
  const n = Math.hypot(lx0 - x, ly0 - y) || 1, ux = (lx0 - x) / n, uy = (ly0 - y) / n, g = c.createRadialGradient(x + ux * r * .75, y + uy * r * .75, 0, x + ux * r * .75, y + uy * r * .75, r * 1.85); g.addColorStop(0, 'rgba(255,255,255,.14)'); g.addColorStop(.45, 'rgba(0,0,0,.1)'); g.addColorStop(1, 'rgba(0,0,0,.85)'); c.fillStyle = g; c.fillRect(x - r, y - r, 2 * r, 2 * r); c.restore();
  if (b.n === 'Saturn') ring(0, Math.PI);
}
function drawSolar() {
  const S = cam.S, al = 1 - smooth(60 * AU, 500 * AU, S); if (S > 40) return;
  world(0, 0, 0); const sx = P.x, sy = P.y, sok = P.ok, sr = SUN.R / S * P.s;
  if (al > .02) for (const b of [...PLANETS, MOON]) {
    const q = b.a / S, v = al * smooth(.025, .05, q); if (v < .02) continue; const cx = b === MOON ? EARTH.x : 0, cy = b === MOON ? EARTH.y : 0, oa = v * (1 - smooth(8, 30, q));
    const at = E => { const u = orbit(b, E); world(cx + u[0], cy + u[1], 0); return [P.x, P.y]; };
    if (oa > .02) {
      c.globalAlpha = oa; if (b.fast && q < 8) blur(at, b.col, 1.6, rate / b.P);
      else { c.globalAlpha = oa * .4; c.strokeStyle = b.col; c.lineWidth = 1; c.beginPath(); let pen = false; for (let i = 0; i <= 180; i++) { const u = at(i / 180 * TAU); if (P.ok) { if (pen) c.lineTo(u[0], u[1]); else c.moveTo(u[0], u[1]); } pen = P.ok; } c.stroke(); }
    }
    c.globalAlpha = v; if (b.fast && b !== foc && !(b === EARTH && globe.on)) { const u = at(.7); if (P.ok && q > .1) label(b.n, u[0] + 6, u[1] - 6, b.col); continue; }
    world(b.x, b.y, 0); if (!P.ok) continue; const r0 = b.R / S * P.s, r = Math.max(r0, b.R > 2e4 * KM ? 4.2 : b === MOON ? 2 : 2.9), x = P.x, y = P.y; if (!seen(x, y, r * 2.4)) continue;
    if (b === EARTH && globe.on) { if (!gl && r0 < 4000) { proj((b.x - cam.x) / S, (b.y - cam.y) / S, -b.R / S); ball({ n: '', col: '#2b5f95' }, P.x, P.y, r0, sx, sy); } if (r0 < 400) { proj((b.x - cam.x) / S, (b.y - cam.y) / S, -b.R / S); hit(b, P.x, P.y, r0); if (r0 < 60) label('Earth', P.x + r0 + 6, P.y - 5, b.col); } continue; }
    ball(b, x, y, r, sok ? sx : x - (sx - x), sok ? sy : y - (sy - y)); hit(b, x, y, r); if (q > .1) label(b.n, x + r * (b.n === 'Saturn' && r > 3.5 ? 2.2 : 1) + 5, y - 5, b.col);
  }
  c.globalAlpha = 1; if (!sok || !seen(sx, sy, sr * 3 + 40)) return;
  const r = Math.max(sr, mix(3, 6, al)), R = r * 3 + 6 * al; if (al > .02) { const g = c.createRadialGradient(sx, sy, r * .6, sx, sy, R); g.addColorStop(0, 'rgba(255,214,120,.7)'); g.addColorStop(1, 'rgba(255,180,70,0)'); c.globalAlpha = al; c.fillStyle = g; c.beginPath(); c.arc(sx, sy, R, 0, TAU); c.fill(); c.globalAlpha = 1; }
  c.beginPath(); c.arc(sx, sy, r, 0, TAU); c.fillStyle = '#ffe9a8'; c.fill(); label('Sun', sx + r + 5, sy - 6, '#ffe9a8'); hit(SUN, sx, sy, r);
}
// How far the arms are pulled now, from the same wave that crosses the sheet.
const pull = () => 2 * height((EARTH.x - cam.x) / cam.S, (EARTH.y - cam.y) / cam.S);
function drawSites() {
  const S = cam.S, skm = S / KM, ex = (EARTH.x - cam.x) / S, ey = (EARTH.y - cam.y) / S, R = EARTH.R / S; if (!globe.on || skm > 7e4) return;
  if (skm > 60) {
    for (const d of DETS) {
      const v = local(sph(d.lat, d.lon)), p = [ex + v[0] * R, ey + v[1] * R, (v[2] - 1) * R]; if (dot(v, [eye[0] - p[0], eye[1] - p[1], eye[2] - p[2]]) < .02) {   // on the far side: a faint marker at the edge of the globe
        if (R > 4 || d.n === 'GEO600') continue; proj(ex, ey, -R); const { x, y, s } = P, rr = R * s; proj(...p); const a = Math.atan2(P.y - y, P.x - x), X = x + rr * Math.cos(a), Y = y + rr * Math.sin(a);
        c.fillStyle = 'rgba(220,235,245,.6)'; c.beginPath(); c.arc(X, Y, 2.5, 0, TAU); c.fill(); label(`${d.n} (far side)`, X + 9 * Math.cos(a), Y + 12 * Math.sin(a), '#a9bdca', Math.cos(a) < 0 ? 'right' : 'left'); hit(d, X, Y, 12); continue;
      }
      proj(...p); if (!P.ok || !seen(P.x, P.y, 20)) continue;
      const { x, y } = P, k = 9, leg = d.A.map(a => { const u = tilt(Math.sin(a * RAD) * k, Math.cos(a * RAD) * k); return [x + u[0], y + u[1]]; });
      for (const [w, s] of [[4.5, 'rgba(4,9,16,.8)'], [2, '#fff']]) { c.lineWidth = w; c.strokeStyle = s; c.lineCap = 'round'; c.beginPath(); c.moveTo(...leg[0]); c.lineTo(x, y); c.lineTo(...leg[1]); c.stroke(); } c.lineCap = 'butt';
      const left = d.n === 'GEO600' || d.n === 'LIGO Hanford'; label(d.n, x + (left ? -12 : 12), y + (d.n === 'GEO600' ? -4 : 12), '#fff', left ? 'right' : 'left'); hit(d, x, y, 10);
    }
    return;
  }
  const d = site, h = pull(), K = KM / S, now = performance.now() / 1000, pt = (e, n, z = 0) => { proj(ex + e * K, ey + n * K, z * K); return [P.x, P.y, P.s, P.ok]; };
  const box = (e, n, w, l, z, az, col) => {   // a building, with its long side along az
    const s = Math.sin(az * RAD), k = Math.cos(az * RAD), q = [[-w, -l], [w, -l], [w, l], [-w, l]].map(([a, b]) => [e + a * k + b * s, n - a * s + b * k]), lo = q.map(v => pt(...v)), hi = q.map(v => pt(...v, z)); if ([...lo, ...hi].some(v => !v[3])) return;
    const face = (f, m) => { c.fillStyle = `rgb(${col.map(v => Math.round(v * m))})`; c.beginPath(); for (const v of f) c.lineTo(v[0], v[1]); c.closePath(); c.fill(); };
    [0, 1, 2, 3].map(i => { const j = (i + 1) % 4; return [lo[i][2] + lo[j][2], [lo[i], lo[j], hi[j], hi[i]], [.55, .8, .65, .45][i]]; }).sort((a, b) => a[0] - b[0]).forEach(v => face(v[1], v[2])); face(hi, 1);
  };
  const u = Math.max(.05, .028 * skm), far = [];
  d.A.forEach((az, i) => {
    const L = d.len * (1 + (i ? -h : h)), s = Math.sin(az * RAD), k = Math.cos(az * RAD), a = pt(0, 0), b = pt(L * s, L * k), g = pt(d.len * s, d.len * k); if (!a[3] || !b[3]) return;
    const line = (w, col, dash, off = 0) => { c.lineWidth = w; c.strokeStyle = col; c.setLineDash(dash || []); c.lineDashOffset = off; c.beginPath(); c.moveTo(a[0], a[1]); c.lineTo(b[0], b[1]); c.stroke(); c.setLineDash([]); };
    const w = clamp(.02 * K * a[2], 5, 14); line(w + 3, 'rgba(0,0,0,.35)'); line(w, '#c3ccd1'); line(w * .45, '#7a2222'); line(w * .32, '#ff6a55', [14, 12], -now * 240); line(w * .32, '#ffd0a8', [5, 41], now * 240);
    if (Math.abs(h) > .004) { c.strokeStyle = 'rgba(255,255,255,.75)'; c.lineWidth = 1.2; c.setLineDash([3, 3]); c.beginPath(); c.arc(g[0], g[1], 11, 0, TAU); c.stroke(); c.setLineDash([]); }
    far.push([b, () => box((L + u) * s, (L + u) * k, u * .75, u, u * .6, az, [214, 222, 228])]); const m = pt(L * .55 * s, L * .55 * k); label(d.len < 1 ? '600 m' : `${d.len} km`, m[0] + 12, m[1] - 8, '#dbe7ee');
  });
  far.push([pt(0, 0), () => { box(0, 0, u * 1.5, u * 1.5, u * .9, d.A[0], [232, 238, 242]); box(...[-1.9, -1.9].map((v, i) => v * u * (i ? Math.cos(d.A[0] * RAD) + Math.cos(d.A[1] * RAD) : Math.sin(d.A[0] * RAD) + Math.sin(d.A[1] * RAD))), u * .7, u, u * .5, d.A[1], [120, 160, 190]); }]);
  far.sort((a, b) => a[0][2] - b[0][2]).forEach(v => v[1]()); const o = pt(0, 0); if (o[3]) { label(d.n, o[0], o[1] + 26 + u * K * o[2] * 2, '#fff', 'center'); hit(d, o[0], o[1], 24); const w = ripples.reduce((m, q) => q.w > (m ? m.w : .002) ? q : m, null); if (w) label(`${w.e.n} passing`, o[0], o[1] + 44 + u * K * o[2] * 2, '#8fe9ff', 'center'); }
}
const dist = k => k < .9995 * KM ? `${big(k / KM * 1000)} m` : k < .2 * AU ? `${big(k / KM)} km` : k < 5e-5 ? `${big(k / AU)} AU` : k < 1 ? `${+(k * 1000).toPrecision(3)} pc` : k < 1000 ? `${+k.toPrecision(3)} kpc` : k < 1e6 ? `${+(k / 1e3).toPrecision(3)} Mpc` : `${+(k / 1e6).toPrecision(3)} Gpc`;
function edgeLabels() {
  const a = smooth(2.2e6, 6e6, cam.S); if (a < .02) return; c.globalAlpha = a; const fx = -Math.sin(cam.yaw), fy = Math.cos(cam.yaw);
  const at = (r, z, ang) => { const u = Math.cos(ang), v = Math.sin(ang); return proj((r * (fx * u + fy * v) - cam.x) / cam.S, (r * (fy * u - fx * v) - cam.y) / cam.S, z * r / cam.S); };
  at(CMBR, .17, 0); if (P.ok) label('Cosmic microwave background, 380,000 years after the Big Bang', P.x, P.y - 6, '#f0c9a4', 'center');
  at(HOR, 0, Math.PI); if (P.ok) label('Edge of the observable universe, 46 billion light-years away today', P.x, Math.min(P.y + 18, H - (W < 860 ? 225 : 165)), '#c4d4de', 'center');
  c.globalAlpha = 1;
}
function ringLabels(rs) {
  const lb = new Map(SKY.rings.map(r => [r.d * MPC, r.lb])), ang = cam.yaw - .55, [cx, cy] = ringAt(), near = cam.S < .3 * AU; if (cam.S < 60 * KM) return;
  if (cam.S > 6e4 * KM) for (const d of rs) { world(cx + d * Math.cos(ang), cy + d * Math.sin(ang), 0); if (P.ok && seen(P.x, P.y, -20) && P.y < H - 170) label(dist(d) + (lb.has(d) ? `, ${lb.get(d)} billion years ago` : '') + (d === rs[rs.length - 1] && d < 1e5 ? near ? ' from Earth' : ' from the Sun' : ''), P.x + 5, P.y, '#6f8798'); }
}

/* ---------- dock ---------- */
const RUNS = [['O1', -2.4, 127.3], ['O2', 442.3, 711.6], ['O3a', 1294.2, 1477.2], ['O3b', 1508.2, 1655.3], ['O4a', 2809.2, 3046.3], ['O4b', 3131.2, 3423.3], ['O4c', 3423.3, 3717.3]];
const tc = $('trace').getContext('2d'), lc = $('line').getContext('2d'); let TW, TH, LW, LH, last = null;
const HM = Math.max(...GW.map(e => e.h)), lx = v => (v + 10) / (TLAST + 22) * LW;
let lineBg = null;
function paintLine() {
  lineBg = document.createElement('canvas'); lineBg.width = $('line').width; lineBg.height = $('line').height; const lc = lineBg.getContext('2d'); lc.setTransform(dpr, 0, 0, dpr, 0, 0); lc.font = '11px sans-serif'; lc.textAlign = 'left';
  for (const [n, a, b] of RUNS) { lc.fillStyle = '#12263a'; lc.fillRect(lx(a), 12, lx(b) - lx(a), LH - 12); lc.fillStyle = '#8da3b3'; lc.fillText(n, lx(a) + 1, 9); }
  lc.fillStyle = '#4d6070'; for (const e of NOMASS) lc.fillRect(lx(e.t), LH - 3, 1, 3);
  for (const e of GW) { lc.fillStyle = e.c2 === 'BH' ? COL.gwbh : COL.gwns; const h = Math.max(2, (LH - 14) * Math.sqrt(e.h / HM)); lc.fillRect(lx(e.t), LH - h, 1, h); }
}
function drawDock() {
  tc.setTransform(dpr, 0, 0, dpr, 0, 0); tc.clearRect(0, 0, TW, TH); const span = 30 * rate, X = v => TW * (1 - (t - v) / span), mid = TH / 2; tc.strokeStyle = '#26405a'; tc.lineWidth = 1; tc.beginPath(); tc.moveTo(0, mid); tc.lineTo(TW, mid); tc.stroke();
  for (const e of NOMASS) if (e.t <= t && e.t > t - span) { tc.fillStyle = '#617485'; tc.fillRect(X(e.t), mid - 3, 1, 6); }
  tc.lineWidth = 1.3; let lab = -1e9, drawn = 0; last = null; const real = span * DAY < 60, spx = span * DAY / TW;   // spx: seconds per pixel
  for (const e of GW) {
    if (e.t <= t) last = e; if (e.t < t - span * 1.05) continue; if (e.t > t + (real ? span * 2 : 0)) break; if (drawn++ > 150) break;
    const A = (TH / 2 - 2) * e.h / HM, x0 = X(e.t), w = 26; tc.strokeStyle = tc.fillStyle = e.c2 === 'BH' ? COL.gwbh : COL.gwns; tc.beginPath();
    if (real) {   // the actual leading-order chirp, as an envelope where the cycles are finer than a pixel
      const n = 4;
      for (let i = 0; i <= TW * n; i++) {
        const px = i / n, tau = (x0 - px) * spx; let y;
        if (tau > 0) { const T = tau + 60 * e.tM, f = 2 * orbFreq(e, T), am = (1 + tau / (60 * e.tM)) ** -.25; if (f * spx > .4) { if (i % n === 0) { tc.moveTo(px, mid - A * am); tc.lineTo(px, mid + A * am); } continue; } }
        y = chirp(e, tau); tc.lineTo(px, mid - A * y);
      }
    } else for (let i = -w; i <= 8; i += .5) { const s = -i / w, y = i < 0 ? (1 + 9 * s) ** -.7 * (1 - s) * Math.cos(34 * ((s + .02) ** .625 - .0867)) : Math.exp(-i / 2.5) * Math.cos(i * 1.6); tc.lineTo(x0 + i, mid - A * y); }
    tc.stroke();
    if ((e.h > 4e-22 || real) && e.t <= t && x0 - lab > 120) { tc.fillStyle = '#a9bdca'; tc.font = '11px sans-serif'; tc.textAlign = 'right'; tc.fillText(e.n, x0 - w - 2, 11); lab = x0; }
  }
  if (!lineBg) paintLine(); lc.setTransform(1, 0, 0, 1, 0, 0); lc.clearRect(0, 0, lineBg.width, lineBg.height); lc.drawImage(lineBg, 0, 0); lc.setTransform(dpr, 0, 0, dpr, 0, 0);
  lc.fillStyle = '#fff'; lc.fillRect(lx(t) - .5, 0, 1.5, LH);
  $('date').textContent = when(t); $('span').textContent = `Strain at Earth, last ${dur(span * DAY)}`;
  $('last').textContent = (last ? `Latest: ${last.n}, ${sci(last.h)}` : '') + (flying ? `${last ? '. ' : ''}${flying} on the way` : '');
}
// Far in the past the clock is read off the wave front: where a wave arriving now would be, and the lookback time there.
function when(v) {
  if (v < -3650 * 100) { if (rate < GYR / 30) return `${dur(-v * DAY)} ago`; const d = -v * vel; let a = [0, 0]; for (const g of SKY.rings) { if (g.d > d) return `${mix(a[1], g.lb, (d - a[0]) / (g.d - a[0])).toFixed(1)} billion years ago`; a = [g.d, g.lb]; } return `${a[1]} billion years ago`; }
  const i = new Date(SKY.t0 + v * 864e5); if (isNaN(i) || v > 36500) return 'After the last detection'; const z = i.toISOString(); return rate > .2 ? z.slice(0, 10) : rate * DAY > 20 ? z.slice(0, 16).replace('T', ' ') : z.slice(0, rate * DAY > .5 ? 19 : 23).replace('T', ' ');
}
const sci = h => { const n = Math.floor(Math.log10(h)); return `${(h / 10 ** n).toFixed(1)}×10${String(n).replace(/./g, ch => ch === '-' ? '⁻' : '⁰¹²³⁴⁵⁶⁷⁸⁹'[ch])}`; };

/* ---------- card, tooltip, navigation ---------- */
const msun = m => m >= 1e9 ? `${+(m / 1e9).toPrecision(3)} billion M☉` : m >= 1e6 ? `${+(m / 1e6).toPrecision(3)} million M☉` : `${m} M☉`;
const pulsar = q => ({ n: q[0].startsWith('J') || q[0].startsWith('B') ? 'PSR ' + q[0] : q[0], k: 'NS', g: 'Pulsar', f: 'psr', psr: 1, m: null, x: q[1], y: q[2], z: q[3], d: Math.hypot(q[1], q[2], q[3]), spin: q[4], P: q[5], e: 0, c: '', s: '', note: '' });
const spin = p => p < 1 ? `${+(p * 1000).toPrecision(3)} ms` : `${p} s`;
const per = d => d < 1 / 24 ? `${(d * 1440).toFixed(1)} minutes` : d < 2 ? `${(d * 24).toFixed(2)} hours` : d < 1000 ? `${+d.toPrecision(4)} days` : `${(d / 365.25).toFixed(2)} years`;
const esc = s => String(s).replace(/[&<>]/g, m => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' }[m]));
const STAT = { lower_limit: 'Mass is a lower limit', withdrawn_preprint: 'Paper temporarily withdrawn', candidate: 'Candidate' };
function show(o) {
  sel = o; const el = $('card'); el.hidden = !o; if (!o) return; let sub, rows, note = '';
  if (o.info) ({ sub, rows, note } = o.info);
  else if (o.gw) {
    sub = (o.c1 === 'NS' ? 'Binary neutron star' : o.c2 === 'NS' ? 'Black hole with a likely neutron star' : 'Binary black hole') + ` merger, ${o.cat}`;
    rows = [['Masses', `${o.m1} + ${o.m2} M☉`], ['Remnant', o.mf ? `${o.mf} M☉` : 'not reported'], ['Luminosity distance', dist(o.dl * MPC)], ['Redshift', o.red || '< 0.01'], ['Waves traveled', o.lb < 1 ? `${Math.round(o.lb * 1000)} million years` : `${o.lb.toFixed(1)} billion years`], ['Peak strain (est.)', sci(o.h)], ['Signal to noise', o.snr], ['Detected', new Date(SKY.t0 + o.t * 864e5).toISOString().slice(0, 10)]];
    if (o.n !== 'GW170817') note = 'Direction on the map is arbitrary.';
  } else {
    sub = o.g + (STAT[o.s] ? `. ${STAT[o.s]}` : '');
    rows = [['Mass', o.m == null ? 'unknown' : `${o.s === 'lower_limit' ? '> ' : ''}${msun(o.m)}` + (o.lo != null && o.hi > o.lo ? ` (${o.smbh ? msun(o.lo).replace(/ .*/, '') + ' to ' + msun(o.hi).replace(' M☉', '') : +o.lo.toPrecision(4) + ' to ' + +o.hi.toPrecision(4)})` : '')]];
    if (o.pair) rows.push(['Partner', `${o.pair.m} M☉ neutron star`]); else if (o.P && o.c) rows.push(['Companion', o.c]);
    if (o.psr && o.spin) rows.push(['Spin period', spin(o.spin)]);
    if (!o.smbh) rows.push(['Orbital period', o.P ? per(o.P) : o.g.startsWith('Iso') ? 'none, isolated' : o.psr ? 'none known' : 'unknown']); if (o.P && o.e >= .001) rows.push(['Eccentricity', o.e]);
    rows.push(['Distance', (o.a ? 'unknown, drawn at ' : '') + dist(o.d)]); note = o.note; if (o.red) rows.push(['Redshift', o.red]); if (o.ty) rows.push(['Host galaxy', { s: 'spiral', b: 'barred spiral', e: 'elliptical', l: 'lenticular', d: 'dusty elliptical', q: 'quasar host', i: 'small, irregular' }[o.ty[0]] + (o.ty[1] ? ', with jets' : '')]);
  }
  el.innerHTML = `<button class="x" aria-label="Close">×</button><h2>${esc(o.n)}</h2><p>${esc(sub)}</p><dl class="num">${rows.map(r => `<dt>${r[0]}</dt><dd>${esc(r[1])}</dd>`).join('')}</dl>${note ? `<p class="note">${esc(note)}</p>` : ''}<button class="go">Zoom to it</button>${o.gw ? '<button class="go re">Play this merger</button>' : ''}`;
  el.querySelector('.x').onclick = () => show(null); el.querySelector('.go').onclick = () => visit(o); if (o.gw) el.querySelector('.re').onclick = () => visit(o, true);
}
let usual = null, watch = null;   // usual: the clock rate to go back to after a merger close-up
const unslow = () => { if (usual) { const now = t; setRate(usual); t = now; } };   // merger to cue up once the camera has arrived
// Where to point the camera so that o, which may float above the sheet, is centered.
const aim = (o, pitch = cam.pitch) => { const k = (o.z || 0) / Math.tan(pitch); return [o.x - Math.sin(cam.yaw) * k, o.y + Math.cos(cam.yaw) * k]; };
const closest = o => o.gw ? .008 * o.d : o.smbh && o.far ? .02 * o.r : .01;
function visit(o, replay) {
  endPlay(); watch = tour = null;
  if (o.f && !on[o.f]) box[o.f].click();
  if (o.det || o.body) unslow();
  if (o.det) { setSite(o); setFoc(null); goal = siteView(); return; }
  if (o.body) { setFoc(o === SUN || o === EARTH ? null : o); goal = o === EARTH ? { ...VIEWS.earth, pitch: PITCH.earth } : o === SUN ? { ...VIEWS.solar } : at0(4 * o.R); return; }
  setFoc(null); if (!o.gw || replay) unslow();
  if (o.gw && !replay) { goal = { ox: o.x, oy: o.y, S: .014 * o.d, pitch: 1 }; const u = usual || want; const now = t; setRate(.1 / DAY); t = now; usual = u; toast('Clock slowed to 0.1 seconds per second'); }
  else if (o.gw) { beginPlay(o); $('card').hidden = true; goal = { ox: o.x / 2, oy: o.y / 2, S: Math.max(o.d * .62, 2.1e4), pitch: .62 }; rate = want = -launch(o) / 8; tick(); t = launch(o) - 2 * rate; showRate(); watch = o; setPlay(true); toast(`Waves at the true speed of light: ${dur(rate * DAY)} per second`); }
  else { const [ox, oy] = aim(o, .95); goal = { ox, oy, S: o.smbh && o.far ? o.r * 1.5 : o.far ? Math.max(8, o.d * .02) : Math.max(clamp(o.d * .08, .03, .5), Math.abs(o.z) * 1.1), pitch: .95 }; }
}
function pick(x, y) { let b = null, bd = 1e9; for (const q of hits) { const d = Math.hypot(q.x - x, q.y - y); if (d < q.r + 4 && d < bd) { bd = d; b = q.o; } } return b; }
function pickPsr(x, y) { if (!on.psr || cam.S > 30) return null; let b = -1, bd = 6; for (let i = 0; i < PSR.length; i++) { const d = Math.hypot(PS[2 * i] - x, PS[2 * i + 1] - y); if (d < bd) { bd = d; b = i; } } return b < 0 ? null : PSR[b]; }
function setPlay(v) { if (v && t >= T1) t = start(); playing = v; const b = $('pause'); b.textContent = v ? '❚❚' : '▶'; b.setAttribute('aria-label', v ? 'Pause' : 'Resume'); b.title = v ? 'Pause' : 'Resume'; }
const RMIN = 1e-3 / DAY, RMAX = 2 * GYR, LR = Math.log(RMAX / RMIN);
const showRate = () => { const d = dur(rate * DAY); $('tbar').value = Math.log(rate / RMIN) / LR * 1000; $('tbar').setAttribute('aria-valuetext', d + ' per second'); $('rOut').textContent = `1 second = ${d}` + (slowed ? ', slowed for a wave' : ''); };
function setRate(n) {   // keep the wave nearest to arriving where it is on screen
  tour = usual = null; n = clamp(n, RMIN, RMAX); want = n; slowed = null; const e = !live && cam.S >= NEARBY && GW.find(g => g.t > t && g.t - t < 14 * rate); if (e) t = e.t - (e.t - t) / rate * n;
  if (live && n < GYR / 1e3) endPlay(true);
  rate = n; tick(); t = clamp(t, start(), T1); showRate();
}
let toastT; const toast = s => { $('toast').textContent = s; $('toast').style.opacity = 1; clearTimeout(toastT); toastT = setTimeout(() => { $('toast').style.opacity = 0; }, 2200); };
const inSolar = () => cam.S > .02 * AU && cam.S < .01;
// "Play mergers": every merger goes off across the universe at the true speed of light, then the clock slows as the waves close in,
// and the view follows them down to Earth and on to LIGO. Touching the map or the bars ends it.
const U0 = Math.max(...GW.map(e => e.d)) / MPC / LIGHT * GYR * 1.03, WIDEST = 4e6;
function playMergers() { closeList(); show(null); setFoc(null); setSite(DETS[1]); beginPlay('all'); watch = null; goal = { ...at0(WIDEST), pitch: .72, v: 16 }; tour = { p: 0, z: 2, w: 0 }; setPlay(true); }
function stepTour(dt) {
  const T = tour, u = -t, SE = VIEWS.earth.S, ln = Math.log;
  if (T.p === 0) { t = -U0; rate = 2 * GYR; if (!goal || Math.abs(ln(cam.S / goal.S)) < .02) { T.p = 1; goal = null; toast('Every merger, with waves at the true speed of light'); } }
  else if (T.p === 1) {
    rate = clamp(mix(2.2, .22, smooth(ln(.3 * GYR), ln(2.5 * GYR), ln(Math.max(u, 1)))) * (u - 1), .12, 2 * GYR);
    if (u > 2000) cam.S = Math.min(cam.S, WIDEST * (u / (7 * GYR)) ** .97);
    else { if (!T.said) { T.said = 1; toast('Ten years of waves close in on Earth'); } T.z = mix(T.z, 5, 1 - Math.exp(-dt)); cam.S *= Math.exp(-dt * Math.min(T.z, 1.5 * ln(cam.S / SE) + .05)); }
    const w = 1 - smooth(ln(2e4 * KM), ln(1e6 * KM), ln(cam.S)); cam.ox = 0; cam.oy = VIEWS.earth.oy * w; cam.pitch = mix(.72, PITCH.earth, w); if (cam.S < SE * 1.03) { T.p = 2; live = null; }
  } else { want = 1; T.w += dt; if (T.w > 15 && !slowed) { goal = { ...siteView(), v: 2.5 }; tour = null; } }
  if (T.p < 2) { want = rate; showRate(); }
}
$('pause').onclick = () => setPlay(!playing);
$('play').onclick = playMergers;
$('tbar').oninput = e => setRate(RMIN * Math.exp(LR * e.target.value / 1000));
$('hgt').oninput = e => { hk = +e.target.value; $('hOut').textContent = `${hk.toFixed(1)}×`; };
$('about').onclick = () => $('dlg').showModal(); $('credits').onclick = () => $('abt').showModal(); $('abtx').onclick = () => $('abt').close(); $('close').onclick = () => $('dlg').close();
const norm = v => v.toLowerCase().replace(/^psr\s*/, '').replace(/[\s\-−–_+]/g, '');
const INDEX = [...BODIES.map(b => [b.n, b.info.sub, () => b, b === SUN ? 'solar system' : '']), ...DETS.map(d => [d.n, d.info.sub, () => d, d.alt]), ...EM.map(o => [o.n, o.smbh ? o.g : o.g + (o.m ? `, ${o.m} M☉` : ''), () => o, o.alt]), ...GW.map(e => [e.n, `${e.m1} + ${e.m2} M☉`, () => e]),
  ...GAL.filter(g => DRAWN[g.n]).map(g => [g.n, 'Galaxy', () => ({ place: 1, n: g.n, x: g.q[0], y: g.q[1], S: Math.max(g.r * 2, g.d * .01) }), { M31: 'andromeda', M33: 'triangulum', LMC: 'large magellanic cloud', SMC: 'small magellanic cloud' }[g.n]]),
  ...PSR.map(p => [p[0], 'Pulsar', () => pulsar(p)])].map(r => ({ n: r[0], sub: r[1], get: r[2], key: norm(r[0]), alt: norm(r[3] || '') }));
const find = $('find'), list = $('found'); let res = [], cur = 0;
function choose(i) { const o = res[i] && res[i].get(); if (!o) return; find.value = res[i].n; closeList(); find.blur(); if (o.place) { show(null); endPlay(); unslow(); tour = null; setFoc(null); goal = { ox: o.x, oy: o.y, S: o.S, pitch: .95 }; } else { show(o); visit(o); } }
function closeList() { list.hidden = true; find.setAttribute('aria-expanded', 'false'); find.removeAttribute('aria-activedescendant'); }
function mark() { [...list.children].forEach((e, i) => e.setAttribute('aria-selected', i === cur)); if (res.length) find.setAttribute('aria-activedescendant', 'f' + cur); }
function lookup() {
  const v = norm(find.value); if (!v) return closeList();
  const score = e => e.key === v ? 0 : e.key.startsWith(v) ? 1 : e.alt.includes(v) ? 2 : e.key.includes(v) ? 3 : 9;
  res = INDEX.map((e, i) => [score(e), i, e]).filter(q => q[0] < 9).sort((a, b) => a[0] - b[0] || a[1] - b[1]).slice(0, 8).map(q => q[2]); cur = 0; list.innerHTML = '';
  if (!res.length) { const li = document.createElement('li'); li.textContent = 'No match'; li.className = 'none'; list.append(li); }
  res.forEach((e, i) => { const li = document.createElement('li'), sp = document.createElement('span'); li.id = 'f' + i; li.setAttribute('role', 'option'); li.textContent = e.n; sp.textContent = e.sub; li.append(sp); li.onpointerdown = ev => { ev.preventDefault(); choose(i); }; list.append(li); });
  list.hidden = false; find.setAttribute('aria-expanded', 'true'); mark();
}
find.oninput = find.onfocus = lookup; find.onblur = closeList;
find.onkeydown = e => { if (e.key === 'ArrowDown' || e.key === 'ArrowUp') { e.preventDefault(); if (res.length) { cur = (cur + (e.key === 'ArrowDown' ? 1 : -1) + res.length) % res.length; mark(); } } else if (e.key === 'Enter') choose(cur); else if (e.key === 'Escape') { find.value = ''; closeList(); find.blur(); } };
document.querySelectorAll('#views button').forEach(b => { b.onclick = () => { endPlay(); unslow(); tour = null; const v = b.dataset.v, d = v === 'ligo' && DETS[1]; if (d) setSite(d); setFoc(null); goal = d ? siteView() : { ...VIEWS[b.dataset.v], pitch: PITCH[b.dataset.v] }; }; });
const scrub = e => { endPlay(); tour = null; const r = $('line').getBoundingClientRect(); t = clamp((e.clientX - r.left) / r.width * (TLAST + 22) - 10, start(), T1 - .5 * Math.min(1, rate)); hold = performance.now() + 2500; setPlay(playing); }; let hold = 0;
$('line').onpointerdown = e => { $('line').setPointerCapture(e.pointerId); scrub(e); }; $('line').onpointermove = e => { if (e.buttons) scrub(e); };

const SMIN = .7 * KM, SMAX = 2e7, ov = $('ov'), ptr = new Map(); let moved = 0, pinch = 0;
// Below .03 kpc there is nothing but the solar system, so zooming closes in on the body under the pointer, or on home.
const smin = () => foc && foc !== EARTH ? 1.5 * foc.R : cam.S > .004 && Math.hypot(cam.ox, cam.oy) > 6 * cam.S ? .01 : SMIN;
function zoom(f, x, y) {
  goal = tour = null; basis(); let S = cam.S * f;
  if (f < 1 && cam.S < 40 && S >= .03) { world(0, 0, 0); if (P.ok && Math.hypot(P.x - x, P.y - y) < 60) { cam.ox *= f ** 1.4; cam.oy *= f ** 1.4; cam.S = S; place(); return; } }   // aiming near the Sun is close enough
  if (S < .03) { const h = pick(x, y); if (f < 1 && h && h.body && h !== SUN && h !== foc && cam.S < 200 * AU) setFoc(h); if (f < 1 && h && h.det) setSite(h); S = clamp(S, Math.min(cam.S, smin()), SMAX); f = S / cam.S; const k = f < 1 ? f ** 1.4 : f; cam.ox *= k; cam.oy *= k; cam.S = S; place(); return; }
  const h = f < 1 && pick(x, y);
  if (h && h.x != null && !h.body) { S = Math.max(S, Math.min(cam.S, closest(h))); f = S / cam.S; const [ax, ay] = aim(h), k = f ** 1.3; cam.ox = ax + (cam.ox - ax) * k; cam.oy = ay + (cam.oy - ay) * k; cam.S = S; place(); return; }   // close in on whatever is under the pointer
  const g = ground(x, y); S = Math.min(S, SMAX); f = S / cam.S; if (g && Math.hypot(...g) < 4) { cam.ox += g[0] * cam.S * (1 - f); cam.oy += g[1] * cam.S * (1 - f); } cam.S = S;
  if (f > 1 && S > 60) { cam.ox *= .92; cam.oy *= .92; } place();
}
ov.addEventListener('wheel', e => { e.preventDefault(); zoom(Math.exp(clamp(e.deltaY * (e.deltaMode ? 30 : 1), -240, 240) * .0035), e.clientX, e.clientY); }, { passive: false });
ov.onpointerdown = e => { ov.setPointerCapture(e.pointerId); ptr.set(e.pointerId, [e.clientX, e.clientY]); moved = 0; pinch = 0; ov.classList.add('drag'); };
ov.onpointermove = e => {
  mouse = e.pointerType === 'mouse' ? [e.clientX, e.clientY] : null; const p = ptr.get(e.pointerId); if (!p) return;
  const dx = e.clientX - p[0], dy = e.clientY - p[1]; moved += Math.abs(dx) + Math.abs(dy); if (moved > 3) goal = tour = null;
  if (ptr.size === 2) { p[0] = e.clientX; p[1] = e.clientY; const [a, b] = [...ptr.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]); if (pinch) zoom(pinch / d, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2); pinch = d; return; }
  if (e.buttons & 2 || e.shiftKey) { cam.yaw -= dx * .005; cam.pitch = clamp(cam.pitch + dy * .005, .5, 1.55); }
  else { const a = ground(p[0], p[1]), b = ground(e.clientX, e.clientY); if (a && b) { cam.ox += clamp(a[0] - b[0], -1, 1) * cam.S; cam.oy += clamp(a[1] - b[1], -1, 1) * cam.S; } }
  p[0] = e.clientX; p[1] = e.clientY;
};
ov.onpointerup = ov.onpointercancel = e => { ptr.delete(e.pointerId); pinch = 0; ov.classList.remove('drag'); if (moved < 5 && e.type === 'pointerup') { const p = pickPsr(e.clientX, e.clientY); show(pick(e.clientX, e.clientY) || (p && pulsar(p))); } };
ov.onpointerleave = () => { mouse = null; }; ov.oncontextmenu = e => e.preventDefault();
// zoom bar: logarithmic in the view width
const tb = document.getElementById('tticks');
for (const [x, n] of [[1e-3, '1 ms/s'], [1, '1 s/s'], [60, '1 min/s'], [3600, '1 hour/s'], [DAY, '1 day/s'], [YEAR, '1 year/s'], [1e3 * YEAR, '1,000 yr/s'], [1e6 * YEAR, '1 Myr/s'], [1e9 * YEAR, '1 Gyr/s']]) { const el = document.createElement('span'); el.textContent = n; el.style.top = Math.log(x / DAY / RMIN) / LR * 100 + '%'; tb.append(el); }
let thold = 0;
for (const [id, dir] of [['tslow', -1], ['tfast', 1]]) { const b = $(id); b.onpointerdown = e => { b.setPointerCapture(e.pointerId); thold = dir; }; b.onpointerup = b.onpointercancel = b.onlostpointercapture = () => { thold = 0; }; b.onclick = e => { if (!e.detail) setRate(want * 2 ** dir); }; }
const zb = $('zbar'), L0 = Math.log(SMIN), L1 = Math.log(SMAX), WIDE = 2 * TANF * CAM; let zhold = 0;
function zoomTo(S) {   // heads for the selected object if it is in view, otherwise for home
  tour = null; if (foc && foc !== sel && S < cam.S) setFoc(null); S = clamp(S, foc ? smin() : SMIN, SMAX); let ox = cam.ox, oy = cam.oy;
  const a = sel && sel.x != null && !sel.body && cam.S > .004 && aim(sel), away = a && Math.hypot(a[0] - cam.x, a[1] - cam.y);
  if (a && away < 4 * cam.S) { S = Math.max(S, closest(sel)); if (S < cam.S) { const k = Math.min(1, .25 * S / Math.max(away, 1e-30)); ox = a[0] + (ox - a[0]) * k; oy = a[1] + (oy - a[1]) * k; } }
  else { const d = Math.hypot(ox, oy), m = S < .03 ? 0 : S < 8 ? 1.2 * S : Math.max(1.2 * S, 10); if (d > m) { ox *= m / d; oy *= m / d; } }
  goal = { ox, oy, S };
}
zb.oninput = () => zoomTo(Math.exp(mix(L0, L1, +zb.value / 1000)));
for (const [id, dir] of [['zin', -1], ['zout', 1]]) {
  const b = $(id); b.onpointerdown = e => { b.setPointerCapture(e.pointerId); zhold = dir; }; b.onpointerup = b.onpointercancel = b.onlostpointercapture = () => { zhold = 0; };
  b.onclick = e => { if (!e.detail) zoomTo(cam.S * 1.8 ** dir); };
}
for (const [d, n] of [[10 * KM, '10 km'], [1e3 * KM, '1,000 km'], [1e6 * KM, '1 million km'], [AU, '1 AU'], [100 * AU, '100 AU'], [1e-3, '1 pc'], [1, '1 kpc'], [1e3, '1 Mpc'], [1e6, '1 Gpc']]) {
  const el = document.createElement('span'); el.textContent = n; el.style.top = (Math.log(d / WIDE) - L0) / (L1 - L0) * 100 + '%'; $('zticks').append(el);
}
addEventListener('keydown', e => {
  if (/INPUT|BUTTON|SUMMARY/.test(e.target.tagName) || document.querySelector('dialog[open]')) return; const s = .15 * cam.S, cy = Math.cos(cam.yaw), sy = Math.sin(cam.yaw), mv = (a, b) => { goal = tour = null; cam.ox += (a * cy - b * sy) * s; cam.oy += (a * sy + b * cy) * s; };
  const k = { ArrowLeft: () => mv(-1, 0), ArrowRight: () => mv(1, 0), ArrowUp: () => mv(0, 1), ArrowDown: () => mv(0, -1), '+': () => zoom(.8, W / 2, H / 2), '=': () => zoom(.8, W / 2, H / 2), '-': () => zoom(1.25, W / 2, H / 2), ' ': () => setPlay(!playing), Escape: () => show(null), '/': () => find.focus(), '[': () => setRate(want / 2), ']': () => setRate(want * 2) }[e.key]; if (k) { e.preventDefault(); k(); }
});
// Resolution of the 3D layer and of the overlay. Slow machines step down by themselves.
const TIERS = [[1.5, 2], [1, 1.25], [.7, 1], [.5, 1]]; let tier = clamp(+hash.get('tier') || 0, 0, 3), slowT = 0, slowN = 0;
function watchSpeed(gap) { if (gap > 250) { slowT = slowN = 0; return; } slowT += gap; if (++slowN < 50) return; if (slowT / slowN > 24 && tier < 3) { tier++; resize(); } slowT = slowN = 0; }
function resize() {
  const [gq, oq] = TIERS[tier]; dpr = Math.min(devicePixelRatio || 1, oq); lineBg = null; W = innerWidth; H = innerHeight; F = Math.min(H, W * 1.1) / 2 / TANF;
  const gd = Math.min(devicePixelRatio || 1, gq); $('gl').width = W * gd; $('gl').height = H * gd; ov.width = W * dpr; ov.height = H * dpr;
  for (const id of ['trace', 'line']) { const q = $(id), r = q.getBoundingClientRect(); q.width = r.width * dpr; q.height = r.height * dpr; if (id === 'trace') { TW = r.width; TH = r.height; } else { LW = r.width; LH = r.height; } }
}
addEventListener('resize', resize); resize(); moveBodies(); place(); tick(); setRate(1); if (!hash.has('t')) t = start(); if (hash.has('rate')) setRate(+hash.get('rate') / DAY); if (hash.has('t')) t = +hash.get('t'); setPlay(playing); $('hgt').oninput({ target: $('hgt') });
if (innerWidth < 860) $('side').open = false;

/* ---------- loop ---------- */
let prev = performance.now();
// Draw at most about 60 times a second, and not at all while paused with nothing moving.
let wake = performance.now() + 2000; const stir = () => { wake = performance.now() + 1500; };
for (const ev of ['pointerdown', 'pointermove', 'pointerup', 'wheel', 'keydown', 'input', 'click', 'resize']) addEventListener(ev, stir, { capture: true, passive: true });
function frame(now) {
  requestAnimationFrame(frame);   // first, so that an error in one frame cannot stop the rest
  if (now - prev < 12) return; if (!playing && !goal && !zhold && !thold && now > wake) { prev = now; slowT = slowN = 0; return; }
  watchSpeed(now - prev); const dt = Math.min(.05, (now - prev) / 1000); prev = now;
  if (tour && playing) stepTour(dt); tick(); passing(dt); tick(); if (thold) setRate(want * Math.exp(thold * dt * 4));
  if (watch) { t = launch(watch) - 2 * rate; if (!goal || Math.abs(Math.log(cam.S / goal.S)) < .05) watch = null; }
  if (playing && !(tour && tour.p === 0)) {
    t += dt * rate; if (t >= T1) { t = T1; setPlay(false); toast(live && live !== 'all' ? 'The wave has passed Earth' : 'End of the catalog'); }
    if ($('skip').checked && !live && !goal && cam.S < 1500 && now > hold && want > .04 && !inSolar()) {
      const by = cam.S < NEARBY; let a = Infinity; for (const e of GW) if (on[e.f] && (by || e.d / cam.S > VD) && e.t + (by ? 1e-5 : 6 * rate) > t) a = Math.min(a, e.t - (by ? 1.2 * want : (still > .5 ? 2 : 8) * rate));
      if (a < Infinity && a - t > (by ? want : 6 * rate)) { const j = a - t; t += j; if (!by || j > 20 * want) toast(`Skipped ${dur(j * DAY)}`); }
    }
  }
  if (zhold) zoomTo(cam.S * Math.exp(zhold * 1.5));   // eased below, about two decades per second
  if (goal) {
    const k = 1 - Math.exp(-dt * 3.2), s0 = cam.S, dl = Math.log(goal.S / s0), v = (goal.v || 9) * dt; cam.S = s0 * Math.exp(clamp(dl * k, -v, v)); const f = Math.abs(dl) > 1e-4 ? clamp((cam.S - s0) / (goal.S - s0), Math.abs(dl) < 2 ? k : 0, 1) : k;
    cam.ox = mix(cam.ox, goal.ox, f); cam.oy = mix(cam.oy, goal.oy, f); if (goal.pitch) cam.pitch = mix(cam.pitch, goal.pitch, k); if (Math.abs(Math.log(cam.S / goal.S)) < .002 && Math.hypot(cam.ox - goal.ox, cam.oy - goal.oy) < .003 * cam.S) goal = null;
  }
  moveBodies(); turnGlobe(dt); if (foc && cam.S > 60 * AU) setFoc(null); place(); basis(); setRipples(); const rs = rings(); drawSheet(rs);
  c.setTransform(dpr, 0, 0, dpr, 0, 0); c.clearRect(0, 0, W, H); c.font = '12px "Avenir Next","Segoe UI",Ubuntu,sans-serif'; hits = [];
  const zf = clamp((cam.S / 13) ** -.2, .6, 2.6), pk = .142 * clamp((cam.S / 13) ** (cam.S < 13 ? -.2 : -.085), .3, 2.4) * Math.min(1, F / 850);
  ringLabels(rs); edgeLabels(); drawGalaxies(); drawSolar(); drawSites(); drawEM(zf, pk); drawGW(pk * clamp((1.7e6 / cam.S) ** .35, .5, 5));
  if (sel) { if (sel.psr && cam.S < 300) { world(sel.x, sel.y, sel.z); if (P.ok) hit(sel, P.x, P.y, 0); } const h = hits.find(q => q.o === sel); if (h && !(h.o.det && cam.S < 80 * KM)) { c.beginPath(); c.arc(h.x, h.y, h.r + 8, 0, TAU); c.strokeStyle = '#fff'; c.lineWidth = 1.2; c.stroke(); } }
  drawDock(); zb.value = (Math.log(goal ? goal.S : cam.S) - L0) / (L1 - L0) * 1000; zb.setAttribute('aria-valuetext', dist(WIDE * cam.S) + ' across'); $('where').textContent = `${dist(2 * TANF * CAM * cam.S)} across`;
  const o = mouse && !ptr.size ? pick(...mouse) : null, q = mouse && !o && !ptr.size ? pickPsr(...mouse) : null, tip = $('tip'); ov.classList.toggle('hit', !!o); tip.hidden = !(o || q);
  if (o || q) { tip.textContent = o ? o.n + (o.gw ? `, ${o.m1} + ${o.m2} M☉` : o.m ? `, ${msun(o.m)}` : '') : `PSR ${q[0]}` + (q[4] ? `, spins every ${q[4] < 1 ? +(q[4] * 1000).toPrecision(3) + ' ms' : q[4] + ' s'}` : ''); tip.style.left = Math.min(mouse[0] + 14, W - 230) + 'px'; tip.style.top = mouse[1] + 14 + 'px'; }
}
requestAnimationFrame(frame);
