"""Make paper/c2c_refs.bib safe for pdfLaTeX + IEEEtran.bst. Idempotent; rerun after adding entries.

1. Non-ASCII characters -> LaTeX escapes (BibTeX mangles raw UTF-8 accents: "Ángel", invalid
   byte sequences). Unknown characters stop the script instead of being guessed.
2. Title capitalisation: IEEEtran lowercases titles, so words that must keep capitals are braced:
   acronyms and mixed case (iPSC, RNA-seq, GBA1, DaTscan), words with digits, and proper nouns
   (Parkinson, Alzheimer, ...). Other words are left to the style (sentence case).
3. Reports entries without volume/pages/doi (not fixed: needs a metadata lookup).
Usage: python -I scripts/bib_clean.py [--check]
"""
import re
import sys
from pathlib import Path

BIB = Path(__file__).resolve().parents[1] / "paper" / "c2c_refs.bib"

CHARS = {
    "’": "'", "‘": "`", "“": "``", "”": "''", "‐": "-", "‑": "-",
    "–": "--", "—": "---", " ": "~",
    "é": "{\\'e}", "á": "{\\'a}", "ó": "{\\'o}", "í": "{\\'i}", "ú": "{\\'u}",
    "Á": "{\\'A}", "É": "{\\'E}", "Ó": "{\\'O}", "Í": "{\\'I}", "Ú": "{\\'U}",
    "è": "{\\`e}", "à": "{\\`a}", "ò": "{\\`o}",
    "ê": "{\\^e}", "ô": "{\\^o}", "â": "{\\^a}", "î": "{\\^i}",
    "ü": "{\\\"u}", "ö": "{\\\"o}", "ä": "{\\\"a}", "ï": "{\\\"i}", "ë": "{\\\"e}",
    "Ü": "{\\\"U}", "Ö": "{\\\"O}", "Ä": "{\\\"A}",
    "ñ": "{\\~n}", "ã": "{\\~a}", "õ": "{\\~o}", "ç": "{\\c{c}}", "ş": "{\\c{s}}",
    "ı": "{\\i}", "ß": "{\\ss}", "ø": "{\\o}", "å": "{\\aa}",
    "α": "$\\alpha$", "β": "$\\beta$", "Β": "B", "κ": "$\\kappa$",
    "ả": "{\\h{a}}",                  # hook above: \h falls back via @preamble in the bib
    "ầ": "{\\`{\\^a}}", "ấ": "{\\'{\\^a}}", "ệ": "{\\d{\\^e}}", "ể": "{\\h{\\^e}}",
    "đ": "{\\dj}", "Đ": "{\\DJ}", "ć": "{\\'c}", "č": "{\\v{c}}", "š": "{\\v{s}}",
    "ž": "{\\v{z}}", "ł": "{\\l}",
}
PROPER = {"Parkinson", "Parkinson's", "Alzheimer", "Alzheimer's", "Lewy", "Python", "Singapore"}
# multi-word proper names whose capitals must survive (braced as a whole)
PHRASES = ["Parkinson Progression Marker Initiative", "Parkinson's Progression Markers Initiative",
           "Foundational Data Initiative for Parkinson Disease", "Movement Disorder Society",
           "Unified Parkinson's Disease Rating Scale"]


def fix_chars(s):
    out = []
    for ch in s:
        if ord(ch) < 128:
            out.append(ch)
        elif ch in CHARS:
            out.append(CHARS[ch])
        else:
            raise SystemExit(f"unmapped character {ch!r} (U+{ord(ch):04X}); add it to CHARS")
    return "".join(out)


def protect_word(w):
    core = re.sub(r"^[^\w$\\]+|[^\w']+$", "", w)
    if not core or "{" in w or "$" in w or "\\" in w:
        return w
    needs = (re.search(r"[A-Z]", core[1:]) is not None      # iPSC, RNA, DaTscan, GBA1, scRNA
             or (re.search(r"\d", core) and re.search(r"[A-Za-z]", core))  # GBA1, R406W
             or core in PROPER or core.split("-")[0] in PROPER)
    return w.replace(core, "{" + core + "}", 1) if needs else w


def fix_title(t):
    if t.startswith("{") and t.endswith("}") and t.count("{") == 1:   # already fully protected
        return t
    for ph in PHRASES:                        # words inside may already be braced: {Parkinson}
        pat = r"(?<!\{)" + r"\s+".join(r"\{?" + re.escape(w) + r"\}?" for w in ph.split()) + r"(?![\w}])"
        t = re.sub(pat, lambda m: "{" + ph + "}", t)
    parts = re.split(r"(\{[^{}]*\}|\s+)", t)                      # keep braced groups intact
    out = []
    for p in parts:
        if not p or p.isspace() or p.startswith("{"):
            out.append(p)
        else:                                                      # judge each hyphen piece alone:
            out.append("-".join(protect_word(x) for x in p.split("-")))  # RNA-seq -> {RNA}-seq
    return "".join(out)


def main():
    raw = BIB.read_bytes().decode("utf-8")
    nl = "\r\n" if "\r\n" in raw else "\n"
    s = fix_chars(raw.replace("\r\n", "\n"))
    title_re = re.compile(r"(^\s*title\s*=\s*\{)((?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*)(\}\s*,?\s*$)", re.M | re.I)
    s = title_re.sub(lambda m: m.group(1) + fix_title(m.group(2)) + m.group(3), s)
    new = s.replace("\n", nl)
    gaps = []
    for e in re.split(r"\n(?=@)", s):
        m = re.match(r"\s*@(\w+)\s*\{\s*([^,\s]+)", e)
        if m and m.group(1).lower() not in ("comment", "ieeetranbstctl", "preamble"):
            miss = [f for f in ("volume", "pages", "doi") if not re.search(rf"^\s*{f}\s*=", e, re.M | re.I)]
            if miss:
                gaps.append(f"  {m.group(2)}: no {', '.join(miss)}")
    changed = new != raw
    if "--check" in sys.argv:
        print("would change" if changed else "clean")
    elif changed:
        BIB.write_bytes(new.encode("utf-8"))
        print(f"cleaned {BIB.name}")
    else:
        print(f"{BIB.name} already clean")
    if gaps:
        print(f"{len(gaps)} entries with incomplete metadata:")
        print("\n".join(gaps))


if __name__ == "__main__":
    main()
