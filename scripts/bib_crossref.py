"""Fill missing bibliographic metadata in paper/c2c_refs.bib from Crossref (public API).

Only public identifiers leave the machine: each entry's DOI, or, for entries without one, its title and
first-author surname as a search query. A generic User-Agent is sent (no personal contact details).

Per entry:
  * with a DOI: GET /works/{doi}; fill volume, number, pages, journal when they are missing, and report
    (never overwrite) disagreements in year, journal or title;
  * without a DOI: GET /works?query.bibliographic=...; accept the top hit only if its title matches
    closely (similarity >= 0.93) and the first-author surname agrees, then add the DOI and fill as above.
    Anything else is reported for a manual check.
Preprints (Crossref type posted-content) get journal = the server name (e.g. bioRxiv) if no venue is set.

Usage: python -I scripts/bib_crossref.py            # dry run: prints the proposed changes
       python -I scripts/bib_crossref.py --write    # applies them; then run scripts/bib_clean.py
"""
import difflib
import json
import re
import sys
import time
import unicodedata
import urllib.parse
import urllib.request
from pathlib import Path

BIB = Path(__file__).resolve().parents[1] / "paper" / "c2c_refs.bib"
API = "https://api.crossref.org/works"
UA = "c2c-bib-metadata/1.0 (bibliography maintenance script)"
FIELD_RE = r"^\s*{f}\s*=\s*(\{{(?:[^{{}}]|\{{(?:[^{{}}]|\{{[^{{}}]*\}})*\}})*\}}|\"[^\"]*\"|\d+)\s*,?\s*$"


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.load(r)["message"]
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            time.sleep(2 + 3 * attempt)
        except Exception:
            time.sleep(2 + 3 * attempt)
    return None


def field(e, f):
    m = re.search(FIELD_RE.format(f=f), e, re.M | re.I)
    return m.group(1)[1:-1] if m and m.group(1)[0] in "{\"" else (m.group(1) if m else None)


def plain(s):
    s = re.sub(r"\\[a-zA-Z]+\s*|[{}$\\'`\"^~]", "", s or "")
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode()
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def surname(author_field):
    a = (author_field or "").split(" and ")[0]
    a = a.split(",")[0] if "," in a else a.split()[-1] if a.split() else ""
    return plain(a).split()[-1] if plain(a) else ""


def cr_values(w):
    v = {}
    if w.get("volume"):
        v["volume"] = w["volume"]
    if w.get("issue"):
        v["number"] = w["issue"]
    if w.get("page"):
        v["pages"] = w["page"].replace("-", "--")
    elif re.fullmatch(r"[eE]?\d+", w.get("article-number") or ""):   # skip junk like "mds.70549"
        v["pages"] = w["article-number"]
    ct = (w.get("container-title") or [""])[0]
    if w.get("type") == "posted-content":
        ct = (w.get("institution") or [{}])[0].get("name") or ct or w.get("publisher", "")
    v["journal"] = ct
    for k in ("published-print", "published-online", "issued"):
        if w.get(k, {}).get("date-parts", [[None]])[0][0]:
            v["year"] = str(w[k]["date-parts"][0][0])
            break
    v["title"] = (w.get("title") or [""])[0]
    v["type"] = w.get("type")
    v["doi"] = w.get("DOI")
    return v


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    write = "--write" in sys.argv
    raw = BIB.read_bytes().decode("utf-8")
    nl = "\r\n" if "\r\n" in raw else "\n"
    text = raw.replace("\r\n", "\n")
    chunks = re.split(r"\n(?=@)", text)
    out, report = [], []
    for e in chunks:
        m = re.match(r"\s*@(\w+)\s*\{\s*([^,\s]+)\s*,", e)
        if not m or m.group(1).lower() in ("comment", "string", "preamble", "ieeetranbstctl"):
            out.append(e)
            continue
        key = m.group(2)
        doi = field(e, "doi")
        title, author = field(e, "title"), field(e, "author")
        notes, add = [], {}
        if doi:
            doi = re.sub(r"^https?://(dx\.)?doi\.org/", "", doi.strip())
            w = get(f"{API}/{urllib.parse.quote(doi)}")
            if not w:
                report.append(f"{key}: DOI {doi} not found in Crossref; CHECK MANUALLY")
                out.append(e)
                continue
        else:
            q = urllib.parse.urlencode({"query.bibliographic": f"{plain(title)} {surname(author)}", "rows": 3})
            hits = (get(f"{API}?{q}") or {}).get("items", [])
            w = None
            for h in hits:
                sim = difflib.SequenceMatcher(None, plain(title), plain((h.get("title") or [""])[0])).ratio()
                fam = plain(((h.get("author") or [{}])[0]).get("family", ""))
                if sim >= 0.93 and surname(author) and surname(author) in fam.split():
                    w = h
                    break
            if not w:
                best = hits[0] if hits else {}
                report.append(f"{key}: no confident Crossref match (top hit: "
                              f"{(best.get('title') or ['-'])[0][:70]!r}); CHECK MANUALLY")
                out.append(e)
                continue
            add["doi"] = w["DOI"]
            notes.append(f"doi found by title search: {w['DOI']}")
        v = cr_values(w)
        sim = difflib.SequenceMatcher(None, plain(title), plain(v["title"])).ratio()
        if sim < 0.9:
            notes.append(f"TITLE DIFFERS (sim {sim:.2f}): Crossref {v['title'][:80]!r}")
        for f in ("volume", "number", "pages"):
            if v.get(f) and not field(e, f):
                add[f] = v[f]
        jr = field(e, "journal") or field(e, "booktitle")
        if plain(v.get("journal")) == plain(title):                      # Crossref venue = the title: useless
            notes.append("Crossref has no real venue; CHECK MANUALLY")
        elif v.get("journal") and (not jr or plain(jr) == plain(title)):
            if m.group(1).lower() in ("article", "misc") or not jr:
                add["journal"] = v["journal"]
                if jr:
                    notes.append("journal field repeated the title; replaced")
        elif jr and v.get("journal") and difflib.SequenceMatcher(None, plain(jr), plain(v["journal"])).ratio() < 0.8:
            notes.append(f"journal differs: bib {jr[:40]!r} vs Crossref {v['journal'][:40]!r}")
        yr = field(e, "year")
        if v.get("year") and yr and yr != v["year"]:
            notes.append(f"year differs: bib {yr} vs Crossref {v['year']} (kept bib)")
        if not yr and v.get("year"):
            add["year"] = v["year"]
        if v["type"] == "posted-content":
            notes.append(f"preprint ({v['journal'] or 'server unknown'})")
        if add or notes:
            report.append(f"{key}: " + "; ".join([f"+{k}={x}" for k, x in add.items()] + notes))
        if add and write:
            if "journal" in add and (field(e, "journal") is not None):
                e = re.sub(FIELD_RE.format(f="journal"), lambda _: f"  journal = {{{add.pop('journal')}}},", e,
                           count=1, flags=re.M | re.I)
            body = e.rstrip()
            assert body.endswith("}"), key
            body = body[:-1].rstrip()
            if not body.endswith(","):
                body += ","
            body += "".join(f"\n  {k} = {{{x}}}," for k, x in add.items())
            e = body.rstrip(",") + "\n}" + ("\n" if e.endswith("\n") else "")
        out.append(e)
        time.sleep(0.2)
    print("\n".join(report) if report else "nothing to change")
    if write:
        BIB.write_bytes("\n".join(out).replace("\n", nl).encode("utf-8"))
        print(f"written {BIB.name}; now run: python -I scripts/bib_clean.py")


if __name__ == "__main__":
    main()
