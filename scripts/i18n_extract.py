#!/usr/bin/env python3
"""Extrait les textes anglais des pages de share/ (clés des traductions es, ar, zh).

Sources : contenu des éléments data-l="en", attributs data-en, data-en-placeholder, data-en-title, data-tip-en, et second argument
des appels tr(fr, en) du JavaScript. Dans un gabarit JavaScript, chaque ${…} devient {0}, {1}… Les clés sont
normalisées (espaces repliés). Écrit share/i18n/source.json (liste triée) ; avec --check LANG, liste les clés absentes
de share/i18n/LANG.json.

  python3 scripts/i18n_extract.py [--check es]
"""
import json, re, sys
from pathlib import Path

SHARE = Path(__file__).resolve().parent.parent / "share"
PAGES = ["eht_home.html", "eht_gui.html", "eht_space.html", "eht_editor.html", "eht_admin.html", "eht_huckel.html",
         "eht_author.html", "eht_teacher.html", "yargla_eht_template.html", "eht_walsh.html", "eht_privacy.html", "eht_methode.html"]


def norm(s):
    return re.sub(r"\s+", " ", s).strip()


def html_spans(s):
    """Contenu interne de chaque élément portant data-l="en" (équilibrage des balises de même nom)."""
    out = []
    for m in re.finditer(r'<([a-zA-Z0-9]+)\b[^>]*\bdata-l="en"[^>]*>', s):
        tag, i, depth = m.group(1), m.end(), 1
        pat = re.compile(rf"<(/?){tag}\b[^>]*>", re.I)
        j = i
        while depth:
            n = pat.search(s, j)
            if not n:
                break
            depth += -1 if n.group(1) else 1
            j = n.end()
        if depth == 0:
            out.append(s[i:n.start()])
    return out


def js_literal(s, i):
    """Littéral JavaScript commençant en s[i] (", ' ou `) : (texte avec {k} pour ${…}, indice après le littéral)."""
    q = s[i]
    if q not in "\"'`":
        return None, i
    j, buf, k = i + 1, [], 0
    while j < len(s):
        c = s[j]
        if c == "\\":
            nxt = s[j + 1]
            buf.append({"n": "\n", "t": "\t", "u": None}.get(nxt, nxt) if nxt != "u" else bytes(s[j:j + 6], "ascii").decode("unicode_escape"))
            j += 6 if nxt == "u" else 2
            continue
        if c == q:
            return "".join(buf), j + 1
        if q == "`" and c == "$" and s[j + 1] == "{":
            depth, j = 1, j + 2
            while j < len(s) and depth:                 # expression : accolades et chaînes imbriquées
                c2 = s[j]
                if c2 in "\"'`":
                    _, j = js_literal(s, j)
                    continue
                depth += {"{": 1, "}": -1}.get(c2, 0)
                j += 1
            buf.append("{%d}" % k)
            k += 1
            continue
        buf.append(c)
        j += 1
    return None, j


def tr_calls(s):
    out = []
    for m in re.finditer(r"\btr\(\s*", s):
        a, j = js_literal(s, m.end())
        if a is None:
            continue
        j = re.compile(r"\s*,\s*").match(s, j)
        if not j:
            continue
        b, _ = js_literal(s, j.end())
        if b:
            out.append(b)
    return out


PAIR = re.compile(r'(?="((?:[^"\\\n]|\\.)*)"\s*,\s*"((?:[^"\\\n]|\\.)*)")')   # deux chaînes consécutives (chevauchantes) : [fr, en]
FRENCH = re.compile(r"[éèêàùçôîœÉ]|\b(le|la|les|des|du|une|un|et|pour|sur|par|dans|aux?)\b", re.I)


def pairs(s):
    """Paires [français, anglais] écrites comme deux chaînes consécutives (titres, aides, modules…)."""
    out = []
    for a, b in PAIR.findall(s):
        fr_like = FRENCH.search(a) or (a[:1].isupper() and b[:1].isupper() and a.lower() != b.lower())
        if a != b and re.search(r"[A-Za-z]{3}", b) and fr_like and not FRENCH.search(b.replace("é", "")):
            out.append(b.replace('\\"', '"'))
    return out


def extract():
    keys = set()
    for p in PAGES:
        s = (SHARE / p).read_text()
        keys.update(norm(x) for x in html_spans(s))
        keys.update(norm(x) for x in re.findall(r'\bdata-(?:en(?:-placeholder|-title)?|tip(?:-mol)?-en)="([^"]*)"', s))
        keys.update(norm(x) for x in tr_calls(s))
        keys.update(norm(x) for x in pairs(s))
        keys.update(norm(x) for x in re.findall(r'\ben:\s*"([^"]+)"', s))
        keys.update(norm(x) for x in re.findall(r'<meta name="title-en" content="([^"]*)"', s))
    gui = (SHARE.parent / "scripts" / "eht-gui").read_text()      # titres et descriptions des exemples, fiches
    keys.update(norm(x) for x in pairs(re.sub(r",\s*\n\s*", ", ", gui)))
    keys.update(norm(e) for f, e in re.findall(r'"(?:title|system)":\s*\["([^"]*)",\s*"([^"]*)"\]', gui))
    h = (SHARE / "eht_huckel.html").read_text()                     # noms de la bibliothèque de molécules (TPLIB)
    i = h.index("const TPLIB"); j = h.index("];", i)
    keys.update(norm(e) for f, e in re.findall(r'\[\s*"[\w-]+",\s*\d+,\s*"([^"]*)",\s*"([^"]*)"', h[i:j]))
    return sorted(k for k in keys if k and re.search(r"[A-Za-z]", re.sub(r"<[^>]+>|\{\d+\}", "", k)))


if __name__ == "__main__":
    keys = extract()
    d = SHARE / "i18n"
    d.mkdir(exist_ok=True)
    (d / "source.json").write_text(json.dumps(keys, ensure_ascii=False, indent=0))
    print(f"{len(keys)} textes -> share/i18n/source.json")
    if len(sys.argv) > 2 and sys.argv[1] == "--check":
        f = d / f"{sys.argv[2]}.json"
        have = json.loads(f.read_text()) if f.exists() else {}
        miss = [k for k in keys if k not in have]
        print(f"{sys.argv[2]} : {len(keys) - len(miss)} traduits, {len(miss)} manquants")
        for k in miss[:20]:
            print("  -", k[:100])
