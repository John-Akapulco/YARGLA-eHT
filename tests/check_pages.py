#!/usr/bin/env python3
"""Test d'affichage des pages de résultats de yargla-eht dans Chrome (sans fenêtre).

Pour une molécule (H2O) et un cristal (diamant), calculés par eht-run, la page est ouverte deux fois dans Chrome :
  * telle quelle : aucune erreur JavaScript, une vignette d'orbitale (dessin SVG) au moins ;
  * avec la case « isosurfaces (Slater) » cochée : aucune erreur, et dans chaque vignette une image des surfaces
    qui contient du bleu (ψ > 0) ; du rouge (ψ < 0) dans l'une des vignettes au moins.
Les pixels sont comptés dans la page même (canvas), le résultat est relu dans le DOM (chrome --dump-dom).

  tests/check_pages.py [DOSSIER]    (EHT_BIND : exécutable bind ; EHT_PYTHON : Python avec ASE ;
                                     CHROME : exécutable de Chrome ou Chromium, sinon cherché)
Code de sortie 0 si tout est conforme, 2 si Chrome, bind ou yargla-eht manque.
"""
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
work = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else tempfile.mkdtemp(prefix="eht_pages.")
os.makedirs(work, exist_ok=True)


def find_chrome():
    cands = [os.environ.get("CHROME"),
             "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
             "/Applications/Chromium.app/Contents/MacOS/Chromium"]
    cands += [shutil.which(n) for n in ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser")]
    return next((c for c in cands if c and os.path.exists(c)), None)


CHROME = find_chrome()
BIND = os.environ.get("EHT_BIND") or os.path.expanduser("~/codes/yaehmop/tightbind/build/bind")
for what, path in (("Chrome (variable CHROME)", CHROME), ("bind (variable EHT_BIND)", BIND),
                   ("yargla-eht (make)", os.path.join(ROOT, "bin", "yargla-eht"))):
    if not path or not os.path.exists(path):
        sys.exit(f"{what} introuvable")
os.environ["EHT_BIND"] = BIND

# Erreurs JavaScript, enregistrées avant tout autre script de la page
HEAD = """<script>window.__errs = [];
addEventListener("error", e => __errs.push(String(e.message || e)));
addEventListener("unhandledrejection", e => __errs.push("promesse : " + String(e.reason)));</script>"""

# Bilan écrit dans la page après le dessin : vignettes, images des isosurfaces et leurs pixels bleus et rouges
TAIL = """<script>addEventListener("load", () => setTimeout(async () => {
  const cards = [...document.querySelectorAll("#gallery svg")], res = [];
  for (const svg of cards) {
    const imgs = [...svg.querySelectorAll("image")].map(i => i.getAttribute("href") || "").filter(h => h.startsWith("data:image/png"));
    let blue = 0, red = 0;
    for (const src of imgs) {
      const im = new Image(); await new Promise(ok => { im.onload = ok; im.onerror = ok; im.src = src; });
      const c = document.createElement("canvas"); c.width = im.width; c.height = im.height;
      const g = c.getContext("2d"); g.drawImage(im, 0, 0);
      const px = g.getImageData(0, 0, c.width, c.height).data;
      for (let q = 0; q < px.length; q += 4) {
        if (px[q + 3] < 128) continue;
        if (px[q + 2] > px[q] + 50) blue++; else if (px[q] > px[q + 2] + 50) red++;
      }
    }
    res.push({ images: imgs.length, blue, red });
  }
  const pre = document.createElement("pre"); pre.id = "__check";
  pre.textContent = JSON.stringify({ errors: __errs, cards: res });
  document.body.appendChild(pre);
}, 0));</script>"""


def run_page(page, iso):
    html = open(page, encoding="utf-8").read()
    if iso:
        html, n = re.subn(r'id="iso">', 'id="iso" checked>', html)
        assert n == 1, "case « isosurfaces » introuvable dans la page"
    html = html.replace("<head>", "<head>" + HEAD, 1).replace("</body>", TAIL + "</body>", 1)
    test = page.replace(".html", "_iso.test.html" if iso else ".test.html")
    open(test, "w", encoding="utf-8").write(html)
    cmd = [CHROME, "--headless=new", "--disable-gpu", "--hide-scrollbars", "--window-size=1400,3000",
           "--virtual-time-budget=20000", f"--user-data-dir={os.path.join(work, 'chrome-profile')}",
           "--dump-dom", "file://" + test]
    if platform.system() == "Linux":
        cmd.insert(1, "--no-sandbox")
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=180).stdout
    m = re.search(r'<pre id="__check">(.*?)</pre>', out, re.S)
    if not m:
        return None
    return json.loads(m.group(1).replace("&quot;", '"').replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&"))


nko = 0


def chk(cond, msg):
    global nko
    nko += not cond
    print(f"  [{'ok' if cond else 'ÉCART'}] {msg}")


open(os.path.join(work, "H2O.xyz"), "w").write("3\neau\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n")
shutil.copy(os.path.join(ROOT, "examples", "03_diamant", "diamant.POSCAR"), work)
print(f"Chrome : {CHROME}\nDossier de travail : {work}")
for name, src, opts in (("H2O", "H2O.xyz", []), ("diamant", "diamant.POSCAR", ["--kmesh", "6", "6", "6"])):
    r = subprocess.run([os.path.join(ROOT, "scripts", "eht-run"), "--no-open", src, *opts],
                       cwd=work, capture_output=True, text=True)
    page = os.path.join(work, f"{name}_eht", f"{name}_view.html")
    if r.returncode or not os.path.exists(page):
        chk(False, f"{name} : eht-run a échoué\n{r.stdout[-800:]}{r.stderr[-800:]}")
        continue
    print(f"{name} :")
    for iso in (False, True):
        mode = "isosurfaces" if iso else "lobes      "
        res = run_page(page, iso)
        if res is None:
            chk(False, f"{mode} : pas de bilan dans la page (script arrêté ou Chrome trop lent)")
            continue
        cards = res["cards"]
        chk(not res["errors"], f"{mode} : erreurs JavaScript : {len(res['errors'])} {res['errors'][:3] if res['errors'] else ''}")
        chk(len(cards) > 0, f"{mode} : {len(cards)} vignettes d'orbitales")
        if iso and cards:
            with_img = sum(c["images"] > 0 and c["blue"] > 50 for c in cards)
            chk(with_img == len(cards), f"{mode} : vignettes avec une surface bleue (ψ > 0) : {with_img}/{len(cards)}")
            chk(any(c["red"] > 50 for c in cards), f"{mode} : surface rouge (ψ < 0) dans au moins une vignette")
        elif cards:
            chk(all(c["images"] == 0 for c in cards), f"{mode} : pas d'image d'isosurface quand la case est décochée")

print(f"\n{nko} écart(s)" if nko else "\nPages conformes.")
sys.exit(1 if nko else 0)
