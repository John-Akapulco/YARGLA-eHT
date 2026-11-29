/* YARGLA-eHT : langues des pages.
 * Le français et l'anglais sont écrits dans les pages (blocs data-l="fr" / data-l="en", fonction tr(fr, en)).
 * L'espagnol, l'arabe et le chinois viennent de share/i18n/<langue>.json : la clé est le texte anglais (espaces
 * repliés), la valeur sa traduction ; une clé avec {0}, {1}… est un modèle (valeurs calculées). Un texte absent du
 * dictionnaire reste en anglais. L'arabe s'affiche de droite à gauche.
 * Servi par scripts/eht-gui à /i18n.js et /i18n/<langue>.json. Licence BSD 2-clauses. */
(function () {
  "use strict";
  const LANGS = { fr: "Français", en: "English", es: "Español", ar: "العربية", zh: "中文" };
  const SHORT = { fr: "FR", en: "EN", es: "ES", ar: "AR", zh: "中文" };
  let lang = null;
  try { lang = localStorage.getItem("eht-lang"); } catch (e) { /* stockage indisponible */ }
  if (!LANGS[lang]) {
    const n = (navigator.language || "").slice(0, 2).toLowerCase();
    lang = LANGS[n] ? n : "en";
  }
  const norm = s => String(s).replace(/\s+/g, " ").trim();
  const dicts = {};

  function load(l) {
    if (l === "fr" || l === "en") return null;
    if (dicts[l]) return dicts[l];
    let d = {};
    try {                                            // petit fichier, lecture synchrone : la page s'affiche traduite
      const x = new XMLHttpRequest();
      x.open("GET", "/i18n/" + l + ".json", false);
      x.send();
      if (x.status === 200) d = JSON.parse(x.responseText);
    } catch (e) { /* page ouverte hors serveur : textes anglais */ }
    const pats = [];
    for (const k of Object.keys(d)) {
      if (!/\{\d+\}/.test(k)) continue;
      const order = [];
      const src = k.replace(/[.*+?^${}()|[\]\\]/g, "\\$&").replace(/\\\{(\d+)\\\}/g, (m, n) => { order.push(+n); return "([\\s\\S]*?)"; });
      try { pats.push({ re: new RegExp("^" + src + "$"), order, value: d[k] }); } catch (e) { /* modèle illisible */ }
    }
    dicts[l] = { map: d, pats };
    return dicts[l];
  }

  // traduction d'un texte anglais dans la langue courante
  function t(en) {
    if (lang === "fr" || lang === "en" || en === undefined || en === null) return en;
    const D = load(lang), k = norm(en);
    if (Object.prototype.hasOwnProperty.call(D.map, k)) return D.map[k];
    for (const p of D.pats) {
      const m = p.re.exec(k);
      if (m) {
        const val = {};
        p.order.forEach((n, i) => { val[n] = m[i + 1]; });
        return p.value.replace(/\{(\d+)\}/g, (x, n) => (val[n] !== undefined ? val[n] : x));
      }
    }
    return en;
  }

  // blocs data-l="en" : texte anglais d'origine gardé dans data-i18n-src, remplacé par sa traduction
  let busy = false;
  function translate(root) {
    if (!root || !root.querySelectorAll) return;
    busy = true;
    const els = [...(root.matches && root.matches('[data-l="en"]') ? [root] : []), ...root.querySelectorAll('[data-l="en"]')];
    for (const el of els) {
      if (el.dataset.i18nSrc === undefined) el.dataset.i18nSrc = el.innerHTML;
      const src = el.dataset.i18nSrc;
      const want = (lang === "fr" || lang === "en") ? src : t(src);
      if (el.innerHTML !== want) el.innerHTML = want;
    }
    busy = false;
  }

  function setRoot() {
    const h = document.documentElement;
    h.lang = lang === "en" ? "en-US" : lang;
    h.dir = lang === "ar" ? "rtl" : "ltr";
  }

  function apply(l) {
    if (l && LANGS[l]) lang = l;
    try { localStorage.setItem("eht-lang", lang); } catch (e) { /* stockage indisponible */ }
    window.I18N.lang = lang;
    setRoot();
    if (document.body) translate(document.body);
    const mt = document.querySelector('meta[name="title-en"]');      // titre d'onglet des pages sans titre traduit
    if (mt) {
      if (mt.dataset.fr === undefined) mt.dataset.fr = document.title;
      document.title = lang === "fr" ? mt.dataset.fr : t(mt.content);
    }
  }

  // boutons de langue : data-lang (pages à drapeaux) et data-v (pages simples), pour les deux familles de pages
  function buttons() {
    return Object.keys(LANGS).map(l =>
      `<button type="button" data-lang="${l}" data-v="${l}" title="${LANGS[l]}" aria-label="${LANGS[l]}" lang="${l}">${SHORT[l]}</button>`).join("");
  }

  // affichage : en espagnol, arabe ou chinois, on montre les blocs anglais (traduits) et on cache les blocs français
  const st = document.createElement("style");
  st.textContent = 'html:not([lang="fr"]) [data-l="fr"] { display: none !important; }' +
                   'html[lang="fr"] [data-l="en"] { display: none !important; }' +
                   '#lang button { font: 600 12px system-ui, sans-serif; min-width: 30px; }' +
                   'html[dir="rtl"] #lang { right: auto !important; left: 16px; }' +
                   'html[dir="rtl"] header { padding-right: 22px !important; padding-left: 110px !important; }' +
                   'html[dir="rtl"] code, html[dir="rtl"] pre, html[dir="rtl"] svg, html[dir="rtl"] input[type=number] { direction: ltr; }';
  document.head.appendChild(st);
  window.I18N = { lang, langs: LANGS, t, apply, buttons, translate };
  setRoot();
  document.addEventListener("DOMContentLoaded", () => {
    apply(lang);
    // contenus ajoutés par le JavaScript des pages
    new MutationObserver(ms => {
      if (busy || lang === "fr" || lang === "en") return;
      for (const m of ms) for (const n of m.addedNodes) if (n.nodeType === 1) translate(n);
    }).observe(document.body, { childList: true, subtree: true });
  });
})();
