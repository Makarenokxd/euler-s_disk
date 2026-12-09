// Данные для графиков отчёта: node report/data/make_data.mjs  (Node ≥ 18, без зависимостей)
// Интегрирует полные уравнения качения (sim/rolling_body.mjs) для сплошного диска и диска с вырезом.
import { writeFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { angles, centerOfMass, contactPoint, cutDisk, initState, normalRatio, step } from "../../sim/rolling_body.mjs";

const HERE = dirname(fileURLToPath(import.meta.url));
const a = 0.038, M = 0.4, h = 2e-5;

function run(body, deg, T, every) {
  let st = initState(body, (deg * Math.PI) / 180);
  const rows = [];
  for (let i = 0; i <= T / h; i++) {
    if (i % every === 0) {
      const P = contactPoint(st, body), G = centerOfMass(st, body);
      rows.push([st.t, (angles(st.Rm).alpha * 180) / Math.PI, P[0] * 1e3, -P[2] * 1e3, G[0] * 1e3, -G[2] * 1e3, normalRatio(st, body)]);
    }
    st = step(st, body, h);
  }
  return rows;
}
const head = "t alpha Px Py Gx Gy N\n";
const fmt = (rows) => head + rows.map((r) => r.map((v) => v.toFixed(5)).join(" ")).join("\n") + "\n";
writeFileSync(join(HERE, "disk30.dat"), fmt(run(cutDisk({ a, M }), 30, 0.6, 50)));
writeFileSync(join(HERE, "cut30.dat"), fmt(run(cutDisk({ a, M, rh: 0.42, e: 0.42 }), 30, 0.6, 50)));
console.log("ok");
