"""Merge the five inventory drafts and check every quoted code line against the checkout."""
import re, json, collections
from pathlib import Path

INV = Path("/home/claude/work_scripts/inventory")
ROOT = Path("/home/claude/leonardodm00/wt-inventory/hpc/Phenomenological_finalv1")
FILES = {
    "A_neuron_synapse": "ASD_fun_BD_cpp.py", "B_astrocyte_couplings": "ASD_fun_BD_cpp.py",
    "C_network_geometry": "ASD_fun_BD_cpp.py", "D1_single_run": "HPC_single_run.py", "D2_main_sweep": "HPC_main_sweep.py",
}
SRC = {n: (ROOT / n).read_text(encoding="utf-8").split("\n") for n in set(FILES.values())}
SRC_STRIPPED = {n: collections.Counter(l.strip() for l in ls) for n, ls in SRC.items()}
ELIDE = re.compile(r"^\s*(\[.*\]|\.\.\..*|\(\d+ .*lines?.*\)|# \.\.\..*)\s*$")
NUM = re.compile(r"^\s*(\d{1,4})\s*[:|]\s?(.*)$")

rows, gate = [], {}
for inv, default_src in FILES.items():
    text = (INV / f"{inv}.md").read_text(encoding="utf-8")
    # ---- summary table
    m = re.search(r"^## Summary table\n(.*?)(?=^## )", text, flags=re.S | re.M)
    for line in m.group(1).split("\n"):
        if not line.startswith("|") or line.startswith("|---") or line.startswith("| Stem"):
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) >= 7:
            rows.append(dict(inv=inv, stem=cells[0].strip("`"), name=cells[1], place=cells[2], symbol=cells[3], form=cells[4], reached=cells[5], label=cells[6]))
    # ---- units and their code blocks
    um = re.search(r"^## Units\n(.*?)(?=^## (?!#))", text, flags=re.S | re.M)
    units = re.split(r"^### ", um.group(1), flags=re.M)[1:]
    n_lines = n_ok = n_units_with_code = 0
    bad = []
    for u in units:
        stem = u.split(" ", 1)[0].strip("`")
        blocks = re.findall(r"```[a-z+]*\n(.*?)```", u, flags=re.S)
        if blocks:
            n_units_with_code += 1
        for b in blocks:
            for raw in b.split("\n"):
                if not raw.strip() or ELIDE.match(raw):
                    continue
                n_lines += 1
                mm = NUM.match(raw)
                ok = False
                if mm:
                    k, txt = int(mm.group(1)), mm.group(2)
                    for src in SRC.values():
                        if k <= len(src) and src[k - 1].strip() == txt.strip():
                            ok = True
                    if not ok and any(txt.strip() in c for c in SRC_STRIPPED.values()):
                        ok = True  # right text, other line number
                        bad.append((stem, "line number off", raw.strip()[:90]))
                else:
                    ok = any(raw.strip() in c for c in SRC_STRIPPED.values())
                if ok:
                    n_ok += 1
                else:
                    bad.append((stem, "not found", raw.strip()[:90]))
    gate[inv] = dict(units=len(units), with_code=n_units_with_code, quoted_lines=n_lines, found=n_ok, problems=bad)

stems = collections.Counter(r["stem"] for r in rows)
print("units in the summary tables:", len(rows), "| distinct stems:", len(stems))
print("stems used in more than one file:", sorted(s for s, c in stems.items() if c > 1))
for inv in FILES:
    g = gate[inv]
    print(f"{inv:24s} units {g['units']:3d} (table {sum(r['inv']==inv for r in rows):3d}) | quoted lines {g['quoted_lines']:4d}, found verbatim {g['found']:4d} | problems {len(g['problems'])}")
    for p in g["problems"][:6]:
        print("      ", p)

def reach(r):
    t = r["reached"].lower()
    if "not called" in t or "not reached" in t: return "not reached"
    if "neuronal and full" in t or "both" in t: return "Neuronal and Full"
    if "full only" in t: return "Full only"
    if "neuronal only" in t: return "Neuronal only"
    if "could not tell" in t: return "could not tell"
    return "other: " + r["reached"][:40]
c = collections.Counter((r["stem"].split("-")[0], reach(r)) for r in rows)
areas = sorted(set(a for a, _ in c))
cats = ["Neuronal and Full", "Full only", "Neuronal only", "not reached", "could not tell"]
print("\narea  " + "  ".join(f"{x[:14]:>14s}" for x in cats) + "   other")
for a in areas:
    other = sum(v for (aa, cc), v in c.items() if aa == a and cc not in cats)
    print(f"{a:5s} " + "  ".join(f"{c.get((a, x), 0):14d}" for x in cats) + f"   {other}")
tot = collections.Counter(reach(r) for r in rows)
print("total", dict(tot))
print("with an existing label:", [(r["stem"], r["label"]) for r in rows if r["label"].lower() not in ("none", "", "-", "no")][:20])
json.dump(rows, open(INV / "merged_units.json", "w"), indent=1)
