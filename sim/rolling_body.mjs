// Тонкий диск радиуса a, катящийся без проскальзывания по горизонтальной плоскости,
// с центром масс G, смещённым на d от геометрического центра C (диск с круглым вырезом).
// Уравнения Ньютона–Эйлера с неголономной связью (theory.md, раздел 2, без предположения о симметрии):
//   M a_G = F − M g ŷ,   I_G ω̇ + ω × I_G ω = (P − G) × F,   v_G = ω × (G − P).
// Мир: ось y вверх (как в three.js). Тело: ось диска — локальная y, смещение ЦМ — вдоль локальной +x.
// Состояние: Rm — поворот тело→мир (3×3, по строкам), w — угловая скорость (мир), C — центр диска (мир).

export const G_ACC = 9.81;

const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const mul = (a, k) => [a[0] * k, a[1] * k, a[2] * k];
const norm = (a) => Math.hypot(a[0], a[1], a[2]);
const matVec = (m, v) => [dot(m[0], v), dot(m[1], v), dot(m[2], v)];
const col = (m, j) => [m[0][j], m[1][j], m[2][j]];
const UP = [0, 1, 0];

function solve3(A, b) {
  const det = (m) =>
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) -
    m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
    m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
  const D = det(A);
  const out = [];
  for (let j = 0; j < 3; j++) {
    const Aj = A.map((row, i) => row.map((v, k) => (k === j ? b[i] : v)));
    out.push(det(Aj) / D);
  }
  return out;
}

/**
 * Геометрия и инерция диска радиуса a (м), массы M (кг), с круглым вырезом радиуса rh·a,
 * центр выреза на расстоянии e·a от центра (в сторону −x). Тонкий диск.
 */
export function cutDisk({ a = 0.038, M = 0.4, rh = 0, e = 0 } = {}) {
  const fHole = rh * rh; // доля площади (массы) выреза от целого диска
  const Mfull = M / (1 - fHole);
  const mh = Mfull * fHole;
  const R2 = a * a, r2 = (rh * a) ** 2, ex = -e * a; // центр выреза (ex, 0, 0)
  // Моменты инерции относительно центра диска C, оси тела: x (к ЦМ), y (ось диска), z.
  let Ixx = 0.25 * Mfull * R2 - 0.25 * mh * r2;
  let Iyy = 0.5 * Mfull * R2 - (0.5 * mh * r2 + mh * ex * ex);
  let Izz = 0.25 * Mfull * R2 - (0.25 * mh * r2 + mh * ex * ex);
  const d = (-mh * ex) / M; // смещение ЦМ вдоль +x
  // Перенос к центру масс (теорема Штейнера, смещение вдоль x).
  Iyy -= M * d * d;
  Izz -= M * d * d;
  return { a, M, d, I: [Ixx, Iyy, Izz], rh, e };
}

function contact(Rm, C, a) {
  const n = col(Rm, 1);
  const wv = sub(UP, mul(n, dot(UP, n)));
  const s = norm(wv);
  const u = mul(wv, -1 / s); // от центра к нижней точке обода
  return { n, wv, s, u, P: add(C, mul(u, a)) };
}

function deriv(st, body) {
  const { Rm, w, C } = st;
  const { a, M, d, I } = body;
  const { n, wv, s, u, P } = contact(Rm, C, a);
  const Gp = add(C, mul(col(Rm, 0), d));
  const r = sub(Gp, P);
  // Тензор инерции в мире: Rm·diag(I)·Rmᵀ.
  const Iw = [0, 1, 2].map((i) => [0, 1, 2].map((j) => Rm[i][0] * I[0] * Rm[j][0] + Rm[i][1] * I[1] * Rm[j][1] + Rm[i][2] * I[2] * Rm[j][2]));
  const vC = cross(w, sub(C, P));
  const vG = cross(w, r);
  // Скорость точки касания как геометрической точки обода: Ṗ = v_C + a·u̇.
  const ndot = cross(w, n);
  const wdot = sub(mul(ndot, -dot(UP, n)), mul(n, dot(UP, ndot)));
  const what = mul(wv, 1 / s);
  const udot = mul(sub(wdot, mul(what, dot(what, wdot))), -1 / s);
  const b = cross(w, sub(sub(vG, vC), mul(udot, a)));
  const r2 = dot(r, r);
  const A = [0, 1, 2].map((i) => [0, 1, 2].map((j) => Iw[i][j] + M * ((i === j ? r2 : 0) - r[i] * r[j])));
  const rhs = sub(mul(cross(w, matVec(Iw, w)), -1), mul(cross(r, add(b, mul(UP, G_ACC))), M));
  const wd = solve3(A, rhs);
  const aG = add(cross(wd, r), b);
  const F = mul(add(aG, mul(UP, G_ACC)), M);
  // Ṙ = [ω]× R
  const Rd = [0, 1, 2].map((j) => cross(w, col(Rm, j)));
  return { Rd: [0, 1, 2].map((i) => [Rd[0][i], Rd[1][i], Rd[2][i]]), wd, vC, F, s };
}

function axpy(st, k, h) {
  return {
    Rm: st.Rm.map((row, i) => row.map((v, j) => v + h * k.Rd[i][j])),
    w: add(st.w, mul(k.wd, h)),
    C: add(st.C, mul(k.vC, h)),
  };
}

function orthonormalize(Rm) {
  let x = col(Rm, 0), y = col(Rm, 1);
  y = mul(y, 1 / norm(y));
  x = sub(x, mul(y, dot(x, y)));
  x = mul(x, 1 / norm(x));
  const z = cross(x, y);
  return [0, 1, 2].map((i) => [x[i], y[i], z[i]]);
}

/** Один шаг RK4. */
export function step(st, body, h) {
  const k1 = deriv(st, body);
  const k2 = deriv(axpy(st, k1, h / 2), body);
  const k3 = deriv(axpy(st, k2, h / 2), body);
  const k4 = deriv(axpy(st, k3, h), body);
  const comb = (f) => (i, j) => (f(k1, i, j) + 2 * f(k2, i, j) + 2 * f(k3, i, j) + f(k4, i, j)) / 6;
  const Rk = { Rd: [0, 1, 2].map((i) => [0, 1, 2].map((j) => comb((k, a, b) => k.Rd[a][b])(i, j))),
    wd: [0, 1, 2].map((i) => comb((k, a) => k.wd[a])(i)), vC: [0, 1, 2].map((i) => comb((k, a) => k.vC[a])(i)) };
  const nx = axpy(st, Rk, h);
  nx.Rm = orthonormalize(nx.Rm);
  // Связь «обод касается стола»: высоту центра берём из геометрии, чтобы не копилась ошибка.
  const c = contact(nx.Rm, nx.C, body.a);
  nx.C = [nx.C[0], nx.C[1] - c.P[1], nx.C[2]];
  nx.t = (st.t || 0) + h;
  return nx;
}

/** Ориентация по углам сцены: курс φ, наклон α, собственный поворот ψ (R = R_y(φ)·R_z(−α)·R_y(ψ)). */
export function orientation(phi, alpha, psi) {
  const Ry = (t) => [[Math.cos(t), 0, Math.sin(t)], [0, 1, 0], [-Math.sin(t), 0, Math.cos(t)]];
  const Rz = (t) => [[Math.cos(t), -Math.sin(t), 0], [Math.sin(t), Math.cos(t), 0], [0, 0, 1]];
  const mm = (A, B) => A.map((row) => [0, 1, 2].map((j) => row[0] * B[0][j] + row[1] * B[1][j] + row[2] * B[2][j]));
  return mm(mm(Ry(phi), Rz(-alpha)), Ry(psi));
}

/** Углы сцены из ориентации. */
export function angles(Rm) {
  const n = col(Rm, 1);
  const alpha = Math.acos(Math.max(-1, Math.min(1, n[1])));
  const phi = Math.atan2(-n[2], n[0]);
  // R_y(ψ) = (R_y(φ)R_z(−α))ᵀ·Rm; ψ из элемента [0][0] и [0][2] этой матрицы.
  const M0 = orientation(phi, alpha, 0);
  const T = [0, 1, 2].map((i) => [0, 1, 2].map((j) => M0[0][i] * Rm[0][j] + M0[1][i] * Rm[1][j] + M0[2][i] * Rm[2][j]));
  const psi = Math.atan2(T[0][2], T[0][0]);
  return { phi, alpha, psi };
}

/**
 * Начальное состояние: наклон α, ЦМ повёрнут на угол psi0 от линии «точка касания → центр»,
 * угловая скорость — как у стационарного качения симметричного диска с тем же I₁ (ω ∥ PG, v_G = 0).
 */
export function initState(body, alphaRad, psi0 = Math.PI / 2, phi0 = 0) {
  const Rm = orientation(phi0, alphaRad, psi0);
  const { a, M, I } = body;
  const c = contact(Rm, [0, 0, 0], a);
  const C = [0, -c.P[1], 0];
  const g1 = (I[0] + I[2]) / 2 / (M * a * a) + 0; // средний момент инерции относительно диаметра
  const Om = Math.sqrt(G_ACC / (g1 * a * Math.sin(alphaRad)));
  const P = add(C, mul(c.u, a));
  const Gp = add(C, mul(col(Rm, 0), body.d));
  const r = sub(Gp, P);
  // Знак выбран так, чтобы φ росла, как в сцене.
  const w = mul(r, (Om * Math.sin(alphaRad)) / norm(r));
  return { Rm, w, C, t: 0, Om };
}

export function energy(st, body) {
  const { Rm, w, C } = st;
  const { a, M, d, I } = body;
  const { P } = contact(Rm, C, a);
  const Gp = add(C, mul(col(Rm, 0), d));
  const vG = cross(w, sub(Gp, P));
  const wb = [dot(col(Rm, 0), w), dot(col(Rm, 1), w), dot(col(Rm, 2), w)];
  return 0.5 * M * dot(vG, vG) + 0.5 * (I[0] * wb[0] ** 2 + I[1] * wb[1] ** 2 + I[2] * wb[2] ** 2) + M * G_ACC * Gp[1];
}

/** Нормальная реакция N/(Mg) в текущем состоянии (для контроля отрыва). */
export function normalRatio(st, body) {
  const k = deriv(st, body);
  return k.F[1] / (body.M * G_ACC);
}

export function centerOfMass(st, body) {
  return add(st.C, mul(col(st.Rm, 0), body.d));
}
export function contactPoint(st, body) {
  return contact(st.Rm, st.C, body.a).P;
}
