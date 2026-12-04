#!/usr/bin/env python3
"""
checks/check_readme.py
======================

Consistency checks for README.md (standard library only):

  1. every relative link and image path exists, and every #anchor into a
     markdown file of this repo matches a heading there;
  2. <details> blocks are balanced and every table row has as many cells as
     its header;
  3. number provenance: every number in the README occurs in results.md,
     scan_results.csv, scan_results.txt, checks/verify_kappa_output.md or
     STATUS.md; numbers that come from elsewhere are listed by category
     (archived README, worked arithmetic and commands declared in ALLOW);
  4. nothing lost: every number and every sentence of the archived README
     (docs/README-before-2026-12-04.md) is still present; sentences are matched
     by similarity and the weakest matches are printed for a manual look;
  5. wording: the phrases in BANNED do not occur.

Usage (from the repository root):  python checks/check_readme.py
Exit status 1 if a link, anchor, structure, wording or provenance check has
unresolved entries.
"""
from __future__ import annotations

import difflib
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
README = REPO / "README.md"
ARCHIVE = REPO / "docs" / "README-before-2026-12-04.md"
SOURCES = ["results.md", "scan_results.csv", "scan_results.txt",
           "checks/verify_kappa_output.md", "STATUS.md"]
BANNED = ["does not support", "fails", "merely", "only", "just a"]

# Numbers that are not results: each entry says where it comes from.
ALLOW = {
    "dates and versions": {"2026", "12", "04", "05", "02", "3.11.18", "3.13.18", "11", "13", "18"},
    "map names, step and row numbers, small counts": {"0", "1", "2", "3", "4", "5", "6", "7", "8", "9"},
    "worked by hand in the Try blocks": {"66", "166", "416", "32", "33", "83", "1.5", "2.5", "0.5",
                                         "400"},
    "command arguments and code identifiers": {"100", "500", "20260608", "400000"},
    "plan.md (function tests and acceptance checks)": {"10000", "0.8"},
}

NUM = re.compile(r"(?<![A-Za-z_\d.])\d[\d_]*(?:\.\d+)?(?![\d])")


def norm(text: str) -> str:
    return (text.replace("−", "-").replace("–", "-").replace("—", "-")
            .replace(" ", " ").replace(" ", " "))


def numbers(text: str) -> set[str]:
    text = norm(text)
    text = re.sub(r"\]\([^)]*\)", "]", text)            # link targets
    text = re.sub(r"https?://\S+", " ", text)
    text = re.sub(r"(\d) (\d{3})\b", r"\1\2", text)      # 10 000 -> 10000
    out = set()
    for m in NUM.finditer(text):
        tok = m.group(0).replace("_", "")
        out.add(tok)
    return out


def variants(tok: str) -> set[str]:
    """A README number is backed by a source number that equals it or rounds to it."""
    v = {tok}
    if "." in tok:
        v.add(tok.rstrip("0").rstrip("."))
    return v


def backed(tok: str, pool: set[str]) -> bool:
    if variants(tok) & pool:
        return True
    try:
        x = float(tok)
    except ValueError:
        return False
    dec = len(tok.split(".")[1]) if "." in tok else 0
    for s in pool:
        try:
            y = float(s)
        except ValueError:
            continue
        sdec = len(s.split(".")[1]) if "." in s else 0
        if sdec > dec and abs(round(y, dec) - x) < 10 ** (-dec) / 2 + 1e-12 and abs(y - x) <= 0.5 * 10 ** (-dec) + 1e-12:
            return True
        if sdec < dec and abs(y - x) < 1e-12:
            return True
    return False


def slug(heading: str) -> str:
    h = re.sub(r"[`*]", "", heading.strip().lower())
    h = re.sub(r"[^\w\- ]", "", h, flags=re.UNICODE)
    return h.replace(" ", "-")


def anchors(path: Path) -> set[str]:
    out = set()
    in_code = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("```"):
            in_code = not in_code
        if not in_code and re.match(r"#{1,6} ", line):
            out.add(slug(line.lstrip("#")))
    return out


def sentences(text: str) -> list[str]:
    text = re.sub(r"```.*?```", " ", text, flags=re.S)
    text = re.sub(r"\$\$.*?\$\$", " ", text, flags=re.S)
    text = re.sub(r"!?\[([^\]]*)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"<[^>]+>", " ", text)
    text = re.sub(r"[*`$\\|_{}]", "", text)
    parts = []
    for block in re.split(r"\n\s*\n|\n(?=[-#\d])", text):
        for s in re.split(r"(?<=[.:;])\s+", " ".join(block.split())):
            s = s.strip(" -#")
            if len(s) >= 25:
                parts.append(s.lower())
    return parts


def main() -> int:
    readme = README.read_text(encoding="utf-8")
    problems = 0

    # 1. links and anchors
    print("== 1. relative links, images, anchors")
    targets = re.findall(r"\]\(([^)\s]+)\)", readme) + re.findall(r'(?:src|href)="([^"]+)"', readme)
    n_rel = 0
    for t in sorted(set(targets)):
        if t.startswith(("http://", "https://", "mailto:")):
            continue
        n_rel += 1
        path, _, frag = t.partition("#")
        f = REPO / path if path else README
        if not f.exists():
            print(f"   MISSING file: {t}")
            problems += 1
        elif frag and f.suffix == ".md" and frag not in anchors(f):
            print(f"   MISSING anchor: {t}")
            problems += 1
    ext = sorted({t for t in targets if t.startswith("http")})
    print(f"   {n_rel} relative targets checked; {len(ext)} external links not fetched here:")
    for t in ext:
        print(f"     {t}")

    # 2. structure
    print("== 2. structure")
    opens, closes = readme.count("<details>"), readme.count("</details>")
    print(f"   details: {opens} opened, {closes} closed; summaries: {readme.count('<summary>')}")
    problems += opens != closes or opens != readme.count("<summary>")
    header = None
    in_code = False
    for i, line in enumerate(readme.splitlines(), 1):
        if line.startswith("```"):
            in_code = not in_code
        if in_code or not line.startswith("|"):
            header = None
            continue
        cells = len(re.split(r"(?<!\\)\|", line.strip().strip("|")))
        if header is None:
            header = cells
        elif cells != header:
            print(f"   table row with {cells} cells under a {header}-cell header: line {i}")
            problems += 1
    print(f"   fences: {readme.count('```')} (even: {readme.count('```') % 2 == 0})")
    problems += readme.count("```") % 2

    # 3. number provenance
    print("== 3. number provenance")
    pool = set()
    for name in SOURCES:
        pool |= numbers((REPO / name).read_text(encoding="utf-8"))
    archive_text = ARCHIVE.read_text(encoding="utf-8")
    old_nums = numbers(archive_text)
    allowed = {tok: why for why, toks in ALLOW.items() for tok in toks}
    counts = {"in results.md / scan_results.* / verify_kappa_output.md / STATUS.md": [],
              "from the archived README": []}
    unresolved = []
    for tok in sorted(numbers(readme), key=lambda t: (len(t), t)):
        if backed(tok, pool):
            counts["in results.md / scan_results.* / verify_kappa_output.md / STATUS.md"].append(tok)
        elif tok in allowed:
            counts.setdefault(allowed[tok], []).append(tok)
        elif backed(tok, old_nums):
            counts["from the archived README"].append(tok)
        else:
            unresolved.append(tok)
    for why, toks in counts.items():
        if toks:
            extra = "" if why.startswith("in results") else ": " + ", ".join(toks)
            print(f"   {len(toks):3d}  {why}{extra}")
    print(f"   {len(unresolved):3d}  UNRESOLVED" + (": " + ", ".join(unresolved) if unresolved else ""))
    problems += len(unresolved)

    # 4. nothing lost
    print("== 4. archived README: numbers and sentences still present")
    new_nums = numbers(readme)
    lost = sorted(t for t in old_nums if not backed(t, new_nums))
    print(f"   numbers: {len(old_nums) - len(lost)} of {len(old_nums)} present"
          + (f"; absent: {', '.join(lost)}" if lost else ""))
    problems += len(lost)
    new_s = sentences(readme)
    weak = []
    old_s = sentences(archive_text)
    for s in old_s:
        best = max((difflib.SequenceMatcher(None, s, t).ratio() for t in new_s), default=0.0)
        if best < 0.72:
            weak.append((best, s))
    print(f"   sentences: {len(old_s) - len(weak)} of {len(old_s)} matched at similarity >= 0.72; "
          f"{len(weak)} below (reworded or restructured, listed for a manual look):")
    for best, s in sorted(weak):
        print(f"     {best:.2f}  {s[:150]}")

    # 5. wording
    print("== 5. wording")
    low = norm(readme).lower()
    for phrase in BANNED:
        hits = [m.start() for m in re.finditer(r"\b" + re.escape(phrase) + r"\b", low)]
        if hits:
            problems += len(hits)
            for h in hits:
                print(f"   '{phrase}': ...{low[max(0, h - 50):h + 50]!r}...")
    print(f"   banned phrases checked: {', '.join(BANNED)}")

    print(f"== result: {'OK' if problems == 0 else str(problems) + ' problem(s)'}")
    return 0 if problems == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
