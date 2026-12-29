"""Shared renderer for the confirmatory forest plots (Figs. 2 and 3 of the J-BHI paper).

Designed at final print size: the SVG user unit is 1 pt and the figure is exactly IEEE \\textwidth
(43 pc = 516 pt) wide, so it is placed with width=\\textwidth at scale 1.0 and every font size below
is the printed size (8 pt text, 7.5 pt ticks; IEEE asks for 8-10 pt, never below 6 pt).
Text widths are measured from the Arial TTF metrics (no fontTools needed), and the renderer refuses
to write a figure in which any text would overrun its column or a CI would leave the axis.

Encoding (identical in both figures, grayscale-safe):
  supported    black filled square        equivalent  blue filled circle
  inconclusive orange filled diamond      not tested  grey open circle, grey text, no p/q
Class is shown three ways: colour, marker shape and the word in the Class column.
Shaded band = registered test-scale equivalence margin |r| < 0.40 (dashed bounds); solid line = r = 0.
CI endpoints within 0.005 of the margin are printed with 3-4 decimals so their side of it is visible.
"""
import struct
from pathlib import Path

FONT_DIR = Path(r"C:\Windows\Fonts")
FAMILY = "Arial, Helvetica, sans-serif"
W = 516.0                                   # IEEE two-column \textwidth, pt
FS, FS_TICK = 8.0, 7.5                      # printed font sizes, pt
ROW, GROUP_GAP, HEAD = 11.0, 14.0, 15.0     # row pitch, group-header pitch, column-header band
INK, INK2, MUTED, RULE, BAND = "#000000", "#3d3d3a", "#8a8984", "#b8b7b2", "#ebebe8"
STYLE = {"supported": (INK, "square", "Supported"),
         "equivalent": ("#2a78d6", "circle", "Equivalent"),
         "inconclusive": ("#eb6834", "diamond", "Inconclusive"),
         "not_tested": (MUTED, "open", "Not tested")}
BOUND, XMIN, XMAX = 0.40, -0.8, 0.8

# column geometry (pt): label | plot | n | r | 90% CI | p/q | class
C_LABEL, C_INDENT = 0.0, 7.0
P0, P1 = 168.0, 302.0
C_N, C_R, C_CI, C_P, C_CLS = 322.0, 351.0, 414.0, 446.0, 457.0


# ---------------------------------------------------------------- font metrics
class _TTF:
    """Advance widths from a TrueType file (head, hhea, hmtx and the (3,1) format-4 cmap)."""

    def __init__(self, path):
        b = path.read_bytes()
        n = struct.unpack(">H", b[4:6])[0]
        t = {b[12 + 16 * i:16 + 16 * i].decode("latin1"): struct.unpack(">II", b[20 + 16 * i:28 + 16 * i])
             for i in range(n)}
        self.upm = struct.unpack(">H", b[t["head"][0] + 18:t["head"][0] + 20])[0]
        nh = struct.unpack(">H", b[t["hhea"][0] + 34:t["hhea"][0] + 36])[0]
        hm = t["hmtx"][0]
        self.adv = [struct.unpack(">H", b[hm + 4 * i:hm + 4 * i + 2])[0] for i in range(nh)]
        self.cmap = self._cmap(b, t["cmap"][0])

    @staticmethod
    def _cmap(b, off):
        n = struct.unpack(">H", b[off + 2:off + 4])[0]
        for i in range(n):
            pid, eid, so = struct.unpack(">HHI", b[off + 4 + 8 * i:off + 12 + 8 * i])
            s = off + so
            if (pid, eid) != (3, 1) or struct.unpack(">H", b[s:s + 2])[0] != 4:
                continue
            seg = struct.unpack(">H", b[s + 6:s + 8])[0] // 2
            end_off = s + 14
            start_off = end_off + 2 * seg + 2
            delta_off = start_off + 2 * seg
            ro_off = delta_off + 2 * seg
            end = struct.unpack(f">{seg}H", b[end_off:end_off + 2 * seg])
            start = struct.unpack(f">{seg}H", b[start_off:start_off + 2 * seg])
            delta = struct.unpack(f">{seg}H", b[delta_off:delta_off + 2 * seg])
            ro = struct.unpack(f">{seg}H", b[ro_off:ro_off + 2 * seg])
            m = {}
            for k in range(seg):
                for c in range(start[k], end[k] + 1):
                    if c == 0xFFFF:
                        continue
                    if ro[k] == 0:
                        g = (c + delta[k]) & 0xFFFF
                    else:
                        a = ro_off + 2 * k + ro[k] + 2 * (c - start[k])
                        g = struct.unpack(">H", b[a:a + 2])[0]
                        g = (g + delta[k]) & 0xFFFF if g else 0
                    m[c] = g
            return m
        raise ValueError("no (3,1) format-4 cmap")

    def width(self, s, size):
        return sum(self.adv[min(self.cmap.get(ord(ch), 0), len(self.adv) - 1)] for ch in s) * size / self.upm


_REG, _BOLD = _TTF(FONT_DIR / "arial.ttf"), _TTF(FONT_DIR / "arialbd.ttf")


def tw(s, size=FS, bold=False):
    return (_BOLD if bold else _REG).width(s, size)


# ---------------------------------------------------------------- primitives
def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def num(v, d=2):
    return f"{v:.{d}f}".replace("-", "\u2212")


def cifmt(v):
    """CI endpoint: 2 decimals, but near the +-0.40 margin enough decimals that the side of the
    margin it lies on is visible (0.39975 prints as 0.3997, never as 0.40 or 0.400)."""
    if abs(abs(v) - BOUND) >= 0.005:
        return num(v)
    for d in (3, 4, 5):
        if abs(abs(round(v, d)) - BOUND) > 1e-9:
            return num(v, d)
    return num(v, 5)


def pfmt(v):
    return num(v, 3) if v < 0.1 else num(v, 2)


def X(v):
    return P0 + (v - XMIN) / (XMAX - XMIN) * (P1 - P0)


def marker(kind, x, y, col, s=1.0):
    r = 3.0 * s
    ring = 'stroke="#ffffff" stroke-width="0.8"'
    if kind == "circle":
        return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r:.2f}" fill="{col}" {ring}/>'
    if kind == "open":
        return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r - 0.4:.2f}" fill="#ffffff" stroke="{col}" stroke-width="1.1"/>'
    if kind == "square":
        q = r * 0.9
        return f'<rect x="{x - q:.2f}" y="{y - q:.2f}" width="{2 * q:.2f}" height="{2 * q:.2f}" fill="{col}" {ring}/>'
    d = r * 1.25
    return (f'<polygon points="{x:.2f},{y - d:.2f} {x + d:.2f},{y:.2f} {x:.2f},{y + d:.2f} {x - d:.2f},{y:.2f}" '
            f'fill="{col}" {ring}/>')


class _Doc:
    def __init__(self):
        self.e, self.over = [], []

    def text(self, x, y, s, anchor="start", size=FS, bold=False, col=INK, lim=None):
        w = tw(s, size, bold)
        left = x - (w if anchor == "end" else w / 2 if anchor == "middle" else 0)
        if lim is not None and not (lim[0] - 0.01 <= left and left + w <= lim[1] + 0.01):
            self.over.append(f"{s!r}: [{left:.1f}, {left + w:.1f}] outside [{lim[0]}, {lim[1]}]")
        b = ' font-weight="bold"' if bold else ""
        self.e.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" text-anchor="{anchor}" fill="{col}"{b}>'
                      f'{esc(s)}</text>')

    def line(self, x1, y1, x2, y2, col=RULE, w=0.5, dash=None, cap="butt"):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.e.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{col}" '
                      f'stroke-width="{w}" stroke-linecap="{cap}"{d}/>')


# ---------------------------------------------------------------- figure
def render(rows, out, stat_header="p or q"):
    """rows: ("group", title) or ("row", dict(label, cls, r, lo, hi, n, stat, bold)).
    stat is a float (tested) or None (not tested: no p/q is shown)."""
    body, y = [], HEAD                          # layout pass: vertical positions
    for kind, v in rows:
        if kind == "group":
            y += GROUP_GAP
            body.append(("g", y - 3.5, v))
        else:
            y += ROW
            body.append(("r", y - ROW / 2, v))
    y_end = y + 4.0
    H = y_end + 25.0
    d = _Doc()
    base = 2.9                                  # baseline offset below a row centre (8 pt Arial)
    # furniture behind the marks: equivalence band, its bounds, r = 0
    d.e.append(f'<rect x="{X(-BOUND):.2f}" y="{HEAD:.2f}" width="{X(BOUND) - X(-BOUND):.2f}" '
               f'height="{y_end - HEAD:.2f}" fill="{BAND}"/>')
    for b in (-BOUND, BOUND):
        d.line(X(b), HEAD, X(b), y_end, MUTED, 0.5, "2 1.5")
    d.line(X(0), HEAD, X(0), y_end, INK2, 0.6)
    # booktabs-style rules and column header
    d.line(0, 0.4, W, 0.4, INK, 0.8)
    d.line(0, HEAD, W, HEAD, INK, 0.5)
    d.line(0, y_end, W, y_end, INK, 0.5)
    hy = HEAD - 4.5
    d.text(C_LABEL, hy, "Phenotype and outcome", bold=True, lim=(0, P0 - 6))
    d.text((P0 + P1) / 2, hy, "Partial r, 90% CI", "middle", bold=True, lim=(P0, P1))
    d.text(C_N, hy, "n", "end", bold=True)
    d.text(C_R, hy, "r", "end", bold=True)
    d.text(C_CI, hy, "90% CI", "end", bold=True)
    d.text(C_P, hy, stat_header, "end", bold=True, lim=(C_CI + 4, C_P))
    d.text(C_CLS, hy, "Class", bold=True)
    for k, yc, v in body:
        if k == "g":                            # group header: must fit the label column
            d.text(C_LABEL, yc, v, bold=True, lim=(0, P0 - 6))
            continue
        col, mk, name = STYLE[v["cls"]]
        tcol = INK if v["cls"] != "not_tested" else MUTED
        big = v.get("bold", False)
        d.text(C_INDENT, yc + base, v["label"], bold=big, col=tcol, lim=(0, P0 - 6))
        if v["lo"] < XMIN or v["hi"] > XMAX:
            raise SystemExit(f"CI of {v['label']!r} exceeds the axis; widen XMIN/XMAX")
        d.line(X(v["lo"]), yc, X(v["hi"]), yc, col, 1.4 if big else 1.1, cap="round")
        d.e.append(marker(mk, X(v["r"]), yc, col, 1.3 if big else 1.0))
        d.text(C_N, yc + base, str(v["n"]), "end", col=tcol, lim=(P1 + 4, C_N))
        d.text(C_R, yc + base, num(v["r"]), "end", col=tcol, lim=(C_N + 4, C_R))
        d.text(C_CI, yc + base, f"{cifmt(v['lo'])}, {cifmt(v['hi'])}", "end", col=tcol, lim=(C_R + 4, C_CI))
        d.text(C_P, yc + base, pfmt(v["stat"]) if v["stat"] is not None else "\u2013", "end", col=tcol,
               lim=(C_CI + 4, C_P))
        d.e.append(marker(mk, C_CLS + 3.5, yc, col, 0.9))
        d.text(C_CLS + 10, yc + base, name, col=tcol, lim=(C_CLS, W))
    # x axis
    d.line(P0, y_end, P1, y_end, INK2, 0.5)
    for t in (-0.8, -0.4, 0.0, 0.4, 0.8):
        d.line(X(t), y_end, X(t), y_end + 2.5, INK2, 0.5)
        d.text(X(t), y_end + 10.5, num(t, 1), "middle", FS_TICK, col=INK2)
    d.text((P0 + P1) / 2, y_end + 21, "Partial correlation r", "middle", col=INK)
    # key for the band, under the label column
    ky = y_end + 10.5
    d.e.append(f'<rect x="{C_INDENT:.2f}" y="{ky - 6.5:.2f}" width="11" height="7" fill="{BAND}" '
               f'stroke="{MUTED}" stroke-width="0.5" stroke-dasharray="2 1.5"/>')
    d.text(C_INDENT + 15, ky, "Registered equivalence margin, |r| < 0.40", size=FS_TICK, col=INK2, lim=(0, P0 - 6))
    if d.over:
        raise SystemExit("text overruns its column:\n  " + "\n  ".join(d.over))
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W * 4 / 3:.2f}" height="{H * 4 / 3:.2f}" '
           f'viewBox="0 0 {W} {H:.2f}" font-family="{FAMILY}">',
           f'<rect width="{W}" height="{H:.2f}" fill="#ffffff"/>'] + d.e + ["</svg>"]
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(svg), encoding="utf-8")
    print(f"written {out} ({W:.0f} x {H:.0f} pt)")
