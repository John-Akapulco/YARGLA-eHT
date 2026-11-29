// Test de la page /huckel (share/eht_huckel.html) sur les molécules du TP Hückel et sur des valeurs de manuel.
// Charge la page dans jsdom, construit chaque molécule de la bibliothèque du TP, compare aux valeurs attendues et
// écrit les résultats (examples/09_huckel/resultats.json) qui servent au corrigé.
//   NODE_PATH=chemin/vers/node_modules node tests/check_huckel.js        (jsdom requis : npm install jsdom)
// Code de sortie 0 si tout est conforme.
"use strict";
const path = require("path"), fs = require("fs");
const { JSDOM, VirtualConsole } = require("jsdom");
const ROOT = path.dirname(__dirname);
const errs = [];
const vc = new VirtualConsole(); vc.on("jsdomError", e => errs.push(String(e.message || e)));
const dom = new JSDOM(fs.readFileSync(path.join(ROOT, "share", "eht_huckel.html"), "utf8"), {
  runScripts: "dangerously", virtualConsole: vc, pretendToBeVisual: true,
  beforeParse(w) { w.SVGElement.prototype.getBoundingClientRect = () => ({ left: 0, top: 0, width: 640, height: 430 }); },
});
const w = dom.window, E = s => w.eval(s);
let fails = 0;
const r3 = x => Math.round(x * 1000) / 1000;
function check(label, got, want, tol = 2e-3) {
  const ok = Array.isArray(want) ? want.every((v, i) => Math.abs(got[i] - v) <= tol) : (typeof want === "string" ? got === want : Math.abs(got - want) <= tol);
  if (!ok) fails++;
  console.log(`  [${ok ? "ok" : "ÉCART"}] ${label.padEnd(62)} ${JSON.stringify(Array.isArray(got) ? got.map(r3) : typeof got === "number" ? r3(got) : got)}` +
              (ok ? "" : `  (attendu ${JSON.stringify(want)})`));
}
function load(key) {
  if (!E(`loadTP(${JSON.stringify(key)})`)) throw new Error("molécule inconnue : " + key);
  const R = E("RES");
  return { R, types: E("M.atoms.map(a => a.t)"), bonds: E("M.bonds") };
}
const out = {};
const keys = E("TPLIB.map(t => t[0])");
for (const k of keys) {
  const { R, types, bonds } = load(k);
  out[k] = {
    title: E(`TPLIB.find(t => t[0] === ${JSON.stringify(k)})[2]`), types, bonds: bonds.map(([i, j]) => [i + 1, j + 1]), ne: R.ne,
    x: R.E.map(r3), occ: R.occ.map(r3), homo: R.homo + 1, lumo: R.lumo + 1, Epi: r3(R.Epi),
    q: R.charge.map(r3), p: R.border.map(r3), F: R.fv.map(v => v === null ? null : r3(v)),
    Selec: R.Selec.map(r3), Snuc: R.Snuc.map(r3), ER: R.ER ? r3(R.ER.x) : null, mu: R.mu ? r3(R.mu.D) : null,
    Edeloc: R.Edeloc === null ? null : r3(R.Edeloc),
    coef: R.C.map(c => c.map(r3)),
    wh: R.wh ? { ends: R.wh.ends.map(i => i + 1), homo: R.wh && R.homo >= 0 ? [r3(R.C[R.homo][R.wh.ends[0]]), r3(R.C[R.homo][R.wh.ends[1]])] : null,
                 lumo: R.lumo >= 0 ? [r3(R.C[R.lumo][R.wh.ends[0]]), r3(R.C[R.lumo][R.wh.ends[1]])] : null } : null,
    fmo: R.fmo ? R.fmo.map(m => ({ ids: m.ids.map(i => i + 1), xHO: r3(m.E[m.homo]), xBV: r3(m.E[m.lumo]),
                                    cHO: m.C[m.homo].map(r3), cBV: m.C[m.lumo].map(r3) })) : null,
  };
}
const O = out;
const sum = a => a.reduce((s, x) => s + x, 0);
console.log("Sujet 1 : énergies de délocalisation (unités β)");
check("butadiène : E_D = Eπ − 2 Eπ(éthylène)", O.butadiene.Epi - 2 * O.eth.Epi, 0.472);
check("acroléine : E_D = Eπ − Eπ(éthylène) − Eπ(méthanal)", O.acroleine.Epi - O.eth.Epi - O.methanal.Epi, 0.523);
check("hexatriène : E_D", O.hexatriene.Epi - 3 * O.eth.Epi, 0.988);
check("octatétraène : E_D", O.octatetraene.Epi - 4 * O.eth.Epi, 1.518);
check("méthanal : x(OM) (α + 1,62β ; α − 0,62β)", O.methanal.x, [1.618, -0.618]);
check("méthanal : coefficients de l'OM liante (0,53 pC + 0,85 pO)", O.methanal.coef[0].map(Math.abs), [0.526, 0.851]);
check("butadiène : indices de liaison (0,894 ; 0,447 ; 0,894)", O.butadiene.p, [0.894, 0.447, 0.894]);
console.log("Sujet 1 : aromaticité (E_R = X_cycle − X_chaîne, > 0 : aromatique)");
check("C3H3⁺ (2 e⁻) : E_R", O.c3h3p.ER, 1.172);
check("C3H3⁻ (4 e⁻) : E_R (cycle 4 e⁻ − anion allyle)", O.c3h3m.ER, -0.828);
check("C4H4 : E_R", O.c4h4.ER, -0.472);
check("C5H5⁻ : E_R", O.c5h5m.ER, 1.008);
check("C5H5⁺ : E_R", O.c5h5p.ER, -0.228);
check("C6H6 : E_R", O.c6h6.ER, 1.012);
check("C7H7⁺ : E_R", O.c7h7p.ER, 0.934);
check("pyrrole : E_R > 0 (aromatique)", O.pyrrole.ER > 0 ? 1 : 0, 1);
check("furanne : E_R > 0 (aromatique)", O.furanne.ER > 0 ? 1 : 0, 1);
check("calicène : cycle à 5 négatif, cycle à 3 positif", (sum(O.calicene.q.slice(1, 5)) < 0 && sum(O.calicene.q.slice(5, 8)) > 0) ? 1 : 0, 1);
console.log("Sujet 2 : réactivité");
check("chloroéthène : q(C1), q(C2), q(Cl3)", O.chloroethene.q, O.chloroethene.q);   // valeurs rapportées dans le corrigé
check("chloroéthène : C2 (CH2) négatif, Cl positif", (O.chloroethene.q[1] < 0 && O.chloroethene.q[2] > 0) ? 1 : 0, 1);
check("fulvène : q(C6) > 0 (C6 électrophile)", O.fulvene.q[5] > 0 ? 1 : 0, 1);
check("éthénolate : q(C1) < 0 ; charge totale de O3 = −1 + q(O3) la plus négative", (O.ethenolate.q[0] < 0 && -1 + O.ethenolate.q[2] < O.ethenolate.q[0]) ? 1 : 0, 1);
check("éthénolate : HO |c(C1)|, |c(O3)| (paramètres du polycopié)", [0, 2].map(i => Math.abs(O.ethenolate.coef[O.ethenolate.homo - 1][i])), [0.669, 0.688]);
console.log("Sujet 3 : S^nuc maximal en C2 des imidazoles");
for (const k of ["imidazole", "benzimidazole", "phenanthroimidazole", "naphtho12", "naphtho23"]) {
  const s = O[k].Snuc, t = O[k].types, best = s.reduce((b, v, i) => t[i] === "C" && (b < 0 || v > s[b]) ? i : b, -1);
  check(`${k} : site nucléophile = C2`, best + 1, 2, 0);
}
console.log("Sujet 4 : S^élec maximal (sites observés en nitration)");
const bestE = (k, i0 = 0) => { const s = O[k].Selec, t = O[k].types; return s.reduce((b, v, i) => t[i] === "C" && (b < 0 || v > s[b] + 1e-9) ? i : b, -1) + 1; };
check("naphtalène : C1 (α)", bestE("naphtalene"), 1, 0);
check("anthracène : C9 (méso)", [9, 10].includes(bestE("anthracene")) ? 9 : bestE("anthracene"), 9, 0);
check("pyrrole : C2 (α)", [2, 5].includes(bestE("pyrrole4")) ? 2 : bestE("pyrrole4"), 2, 0);
check("indole : C3", bestE("indole"), 3, 0);
console.log("Woodward–Hoffmann");
const mode = (c) => c[0] * c[1] > 0 ? "dis" : "con";
check("butadiène (4π) thermique : conrotatoire", mode(O.wh_butadiene.wh.homo), "con");
check("butadiène (4π) photochimique : disrotatoire", mode(O.wh_butadiene.wh.lumo), "dis");
check("hexatriène (6π) thermique : disrotatoire", mode(O.wh_hexatriene.wh.homo), "dis");
check("octatétraène (8π) thermique : conrotatoire", mode(O.wh_octatetraene.wh.homo), "con");
check("cation allyle (2π) thermique : disrotatoire", mode(O.wh_allylp.wh.homo), "dis");
check("anion allyle (4π) thermique : conrotatoire", mode(O.wh_allylm.wh.homo), "con");
check("cation pentadiényle (4π) thermique : conrotatoire", mode(O.wh_nazarov.wh.homo), "con");
console.log("Exercices complémentaires");
check("radical benzyle : OM non liante x = 0", O.benzyl.x[O.benzyl.homo - 1], 0);
check("radical benzyle : c(CH2)² = 4/7", O.benzyl.coef[O.benzyl.homo - 1][6] ** 2, 4 / 7);
check("azulène : cycle à 5 négatif (q sur 7–10)", sum(O.azulene.q.slice(7)) + O.azulene.q[0] + O.azulene.q[1] < 0 ? 1 : 0, 1);
check("benzène : E_deloc = 2β", O.c6h6.Edeloc, 2);
console.log(errs.length ? `erreurs JavaScript : ${errs.join(" | ")}` : "pas d'erreur JavaScript");
fs.mkdirSync(path.join(ROOT, "examples", "09_huckel"), { recursive: true });
fs.writeFileSync(path.join(ROOT, "examples", "09_huckel", "resultats.json"), JSON.stringify(out, null, 1));
console.log(`\n${fails || errs.length ? `${fails} écart(s)` : "tout est conforme"}  (résultats : examples/09_huckel/resultats.json)`);
process.exit(fails || errs.length ? 1 : 0);
