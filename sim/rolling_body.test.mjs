import assert from "node:assert/strict";
import { describe, it } from "node:test";
import { angles, cutDisk, energy, initState, normalRatio, step } from "./rolling_body.mjs";

const run = (body, deg, T, h = 2e-5) => {
  let st = initState(body, (deg * Math.PI) / 180);
  const E0 = energy(st, body);
  let amin = 90, amax = 0, phi = 0, prev = angles(st.Rm).phi;
  for (let i = 0; i < T / h; i++) {
    st = step(st, body, h);
    const a = angles(st.Rm);
    let dp = a.phi - prev;
    if (dp > Math.PI) dp -= 2 * Math.PI;
    if (dp < -Math.PI) dp += 2 * Math.PI;
    phi += dp; prev = a.phi;
    amin = Math.min(amin, a.alpha); amax = Math.max(amax, a.alpha);
  }
  return { st, E0, E1: energy(st, body), amin: (amin * 180) / Math.PI, amax: (amax * 180) / Math.PI, Om: phi / st.t };
};

describe("rolling rigid body (Newton–Euler + no-slip)", () => {
  it("symmetric disk keeps steady rolling: α const, Ω² sin α = 4g/a, φ grows", () => {
    for (const deg of [30, 5]) {
      const body = cutDisk();
      const r = run(body, deg, 0.3);
      assert.ok(r.amax - r.amin < 1e-3, `α drift ${r.amin}…${r.amax}`);
      const theory = Math.sqrt((4 * 9.81) / (0.038 * Math.sin((deg * Math.PI) / 180)));
      assert.ok(Math.abs(r.Om - theory) / theory < 1e-3, `Ω ${r.Om} vs ${theory}`);
      assert.ok(Math.abs(normalRatio(r.st, body) - 1) < 1e-6, "N = Mg");
    }
  });

  it("conserves energy for the cut disk and keeps rolling (N > 0)", () => {
    const body = cutDisk({ rh: 0.42, e: 0.42 });
    assert.ok(Math.abs(body.d / body.a - 0.09) < 1e-3);
    const r = run(body, 10, 0.5);
    assert.ok(Math.abs(r.E1 - r.E0) / r.E0 < 1e-9, `ΔE/E ${(r.E1 - r.E0) / r.E0}`);
    assert.ok(r.amax - r.amin > 1, "the off-centre CM makes α oscillate");
    assert.ok(r.amin > 7 && r.amax < 13);
    assert.ok(normalRatio(r.st, body) > 0);
  });
});
