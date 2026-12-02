// Test des isosurfaces des orbitales (code entre /*ISO-BEGIN*/ et /*ISO-END*/ de share/yargla_eht_template.html).
//
//   * normalisation des orbitales de Slater de la table STO (∫ψ² = 1 sur la grille) : H 1s, C 2s et 2p, O 2p,
//     Fe 4s, 4p et les cinq 3d (double zêta) ;
//   * signe et orientation des lobes : p_x, p_z, d_z2, d_x2−y2 (surface ψ = +t du côté du coefficient positif) ;
//   * molécules calculées par eht-run (H2O, éthylène, [FeH6]4−) : une surface non vide et fermée (chaque arête
//     partagée par deux triangles) pour chaque OM, et lobes + et − symétriques par le plan de H2O pour la HO 1b1.
//
//   node tests/check_iso.js [DOSSIER]     (EHT_BIND : exécutable bind ; EHT_PYTHON : Python avec ASE)
// Sans bind, seules les deux premières parties sont faites. Code de sortie 0 si tout est conforme.
"use strict";
const fs = require("fs"), os = require("os"), path = require("path"), vm = require("vm");
const { execFileSync } = require("child_process");
const ROOT = path.dirname(__dirname);
const A0 = 0.529177210903;

// ---- code des isosurfaces de la page, sans le dessin (DOM), plus une copie qui renvoie la grille
const html = fs.readFileSync(path.join(ROOT, "share", "yargla_eht_template.html"), "utf8");
const b = html.indexOf("/*ISO-BEGIN*/"), e = html.indexOf("/*ISO-END*/");
if (b < 0 || e < 0) { console.error("marqueurs /*ISO-BEGIN*/ et /*ISO-END*/ absents du modèle"); process.exit(2); }
let iso = html.slice(b, e).replace(/function isoPaint[\s\S]*$/, "");
iso += "\n" + iso.match(/function isoMesh[\s\S]*?\n}\n/)[0]
  .replace("function isoMesh", "function isoGrid")
  .replace("let fmax = 0;", "return { F, h };\n  let fmax = 0;");
const ctx = {};
vm.createContext(ctx);
vm.runInContext(iso + "\nthis.isoMesh = isoMesh; this.isoGrid = isoGrid; this.ISO_BAD = ISO_BAD;", ctx);
const { isoMesh, isoGrid, ISO_BAD } = ctx;

let fails = 0;
const ok = (cond, msg) => { console.log(`  [${cond ? "ok" : "ÉCART"}] ${msg}`); if (!cond) fails++; };
const one = (sym, o) => ({ R: [0, 0, 0], sym, s: 0, p: [0, 0, 0], d: {}, ...o });
const centroid = (M, sg) => {
  const c = [0, 0, 0]; let n = 0;
  for (let t = 0; t < M.nt; t++) if (M.sg[t] === sg) {
    for (let v = 0; v < 3; v++) for (let k = 0; k < 3; k++) c[k] += M.tri[9 * t + 3 * v + k];
    n += 3;
  }
  return c.map(x => x / (n || 1));
};
function openEdges(M) {                     // arêtes qui n'appartiennent pas à exactement deux triangles
  const key = o => [0, 1, 2].map(k => Math.round(M.tri[o + k] * 1e4)).join(",");
  const E = new Map();
  for (let t = 0; t < M.nt; t++) {
    const v = [0, 1, 2].map(i => key(9 * t + 3 * i));
    if (v[0] === v[1] || v[1] === v[2] || v[0] === v[2]) continue;          // triangle dégénéré
    for (const [p, q] of [[v[0], v[1]], [v[1], v[2]], [v[2], v[0]]]) {
      const k = p < q ? p + "|" + q : q + "|" + p;
      E.set(k, (E.get(k) || 0) + 1);
    }
  }
  let bad = 0;
  for (const c of E.values()) if (c !== 2) bad++;
  return bad;
}

// ---- 1. normalisation
console.log("Normalisation des orbitales de Slater (∫ψ² sur la grille de la page)");
const cases = [["H", "1s", { s: 1 }], ["C", "2s", { s: 1 }], ["C", "2p_z", { p: [0, 0, 1] }], ["O", "2p_x", { p: [1, 0, 0] }],
               ["Fe", "4s", { s: 1 }], ["Fe", "4p_y", { p: [0, 1, 0] }]];
for (const n of ["dz2", "dx2y2", "dxy", "dxz", "dyz"]) cases.push(["Fe", "3" + n, { d: { [n]: 1 } }]);
for (const [sym, lab, o] of cases) {
  const G = isoGrid([one(sym, o)], 0.25);
  let s = 0;
  for (const v of G.F) s += v * v;
  const I = s * Math.pow(G.h / A0, 3);
  ok(Math.abs(I - 1) < 0.01, `${(sym + " " + lab).padEnd(10)} ∫ψ² = ${I.toFixed(4)}`);
}

// ---- 2. signe et orientation
console.log("Signe et orientation des lobes (surface + du côté du coefficient positif)");
{
  const M = isoMesh([one("Fe", { p: [1, 0, 0] })], 0.25), cp = centroid(M, 1), cm = centroid(M, -1);
  ok(cp[0] > 0.3 && cm[0] < -0.3, `p_x (+1) : lobe + vers +x, lobe − vers −x`);
}
{
  const M = isoMesh([one("Fe", { p: [0, 0, -1] })], 0.25), cp = centroid(M, 1), cm = centroid(M, -1);
  ok(cp[2] < -0.3 && cm[2] > 0.3, `p_z (−1) : lobe + vers −z, lobe − vers +z`);
}
{
  const M = isoMesh([one("Fe", { d: { dz2: 1 } })], 0.25);
  let zp = 0, zm = 0, np = 0, nm = 0;
  for (let t = 0; t < M.nt; t++) {
    const z = Math.abs(M.tri[9 * t + 2]), r = Math.hypot(M.tri[9 * t], M.tri[9 * t + 1]);
    if (M.sg[t] > 0) { zp += z - r; np++; } else { zm += z - r; nm++; }
  }
  ok(np && nm && zp / np > 0 && zm / nm < 0, `d_z2 : lobes + le long de z, anneau − dans le plan xy`);
}
{
  const M = isoMesh([one("Fe", { d: { dx2y2: 1 } })], 0.25);
  let a = 0, c = 0;
  for (let t = 0; t < M.nt; t++) {
    const x = Math.abs(M.tri[9 * t]), y = Math.abs(M.tri[9 * t + 1]);
    if (M.sg[t] > 0) a += x - y; else c += x - y;
  }
  ok(a > 0 && c < 0, `d_x2−y2 : lobes + selon x, lobes − selon y`);
}

// ---- 3. molécules calculées par eht-run
const BIND = process.env.EHT_BIND || path.join(os.homedir(), "codes/yaehmop/tightbind/build/bind");
const VIEW = path.join(ROOT, "bin", "yargla-eht");
if (!fs.existsSync(BIND) || !fs.existsSync(VIEW)) {
  console.log(`Molécules : non testées (${!fs.existsSync(BIND) ? "bind introuvable : EHT_BIND=..." : "yargla-eht non compilé : make"})`);
} else {
  const work = process.argv[2] ? path.resolve(process.argv[2]) : fs.mkdtempSync(path.join(os.tmpdir(), "eht_iso."));
  fs.mkdirSync(work, { recursive: true });
  fs.writeFileSync(path.join(work, "H2O.xyz"), "3\neau\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n");
  for (const f of ["ethylene.xyz", "FeH6.xyz"]) fs.copyFileSync(path.join(ROOT, "examples", "07_fragments", f), path.join(work, f));
  console.log(`Molécules (dossier de travail : ${work})`);
  const env = { ...process.env, EHT_BIND: BIND };
  const mols = [["H2O", []], ["ethylene", []], ["FeH6", ["--charge", "-4"]]];
  for (const [name, opts] of mols) {
    try {
      execFileSync(path.join(ROOT, "scripts", "eht-run"), ["--no-open", `${name}.xyz`, ...opts], { cwd: work, env, stdio: "pipe" });
    } catch (err) {
      ok(false, `${name} : eht-run a échoué\n${String(err.stderr || err.stdout).split("\n").slice(-5).join("\n")}`);
      continue;
    }
    const page = fs.readFileSync(path.join(work, `${name}_eht`, `${name}_view.html`), "utf8");
    const D = JSON.parse(page.match(/const DATA = (\{[\s\S]*?\});\n/)[1]);
    const ko = D.korb[0], nmo = ko.re.length;
    const meshes = [];
    let empty = 0, open = 0, tmax = 0;
    for (let nb = 0; nb < nmo; nb++) {
      const re = ko.re[nb];
      let imax = 0;
      for (let i = 0; i < re.length; i++) if (Math.abs(re[i]) > Math.abs(re[imax])) imax = i;
      const sgn = Math.sign(re[imax]) || 1;          // même convention que la page : plus grand coefficient positif
      const items = D.atoms.map(a => ({ R: a.r, sym: a.s, s: 0, p: [0, 0, 0], d: {} }));
      D.orbitals.forEach((o, i) => {
        const A = items[o.atom - 1], c = sgn * re[i];
        if (o.name === "s") A.s = c;
        else if (o.name[0] === "p") A.p["xyz".indexOf(o.name[1])] = c;
        else A.d[o.name] = c;
      });
      const t0 = Date.now(), M = isoMesh(items, 0.25);
      tmax = Math.max(tmax, Date.now() - t0);
      meshes.push(M);
      if (!M.nt) empty++;
      open += openEdges(M);
    }
    ok(empty === 0 && open === 0 && ISO_BAD.size === 0,
       `${name.padEnd(9)} ${nmo} OM : surfaces non vides ${nmo - empty}/${nmo}, arêtes ouvertes ${open}, ` +
       `éléments sans Slater ${ISO_BAD.size} ; ${tmax} ms au plus par OM`);
    if (name === "H2O") {                             // HO 1b1 : p_x de O seule, antisymétrique par le plan yz
      const M = meshes[D.electrons / 2 - 1], cp = centroid(M, 1), cm = centroid(M, -1);
      const dev = Math.hypot(cp[0] + cm[0], cp[1] - cm[1], cp[2] - cm[2]);
      ok(dev < 0.05 && Math.abs(cp[0]) > 0.3, `H2O HO 1b1 : lobes + et − symétriques par le plan de la molécule (écart ${dev.toFixed(3)} Å)`);
    }
  }
}
console.log(fails ? `\n${fails} écart(s)` : "\nIsosurfaces conformes.");
process.exit(fails ? 1 : 0);
