#!/usr/bin/env python3
"""
spka_compout.py - compare the PKA spectra of two SPECTRA-PKA runs, species by species.

  spka_compout.py ref.out other.out                 interactive (elements or isotopes)
  spka_compout.py ref.out other.out -k e            all elements, no questions
  spka_compout.py ref.out other.out -k i -s Fe56 Ni58

Only the summed spectra are used (Total, "elemental recoil matrix of X", "recoil matrix of X"):
they are per atom of material. For each species, from each file:
  N = number of PKAs [1/s per atom of material] = sum of the PKAs column
  E = mean PKA energy [eV] = AVERAGE PKA ENERGY written in the .out (correct for these spectra)
and d = (file 2 - file 1) / file 1. File 1 is the reference.

Definitions of w (weight), effect (contribution to the change of the Total), shape and of the statistics: see
the user guide, section on spka_compout.py.

Options: -k e|i, -s SPECIES..., --emed out|calc (E from the .out, default, or recomputed
from the spectrum), --top N (species listed in "CONTRIBUTIONS TO THE CHANGE OF THE TOTAL", default 8),
--min-frac W (weight below which a species is "minor", default 1e-3), --min-total X
(skip species with fewer PKAs than X in both files), --csv FILE (write the table as CSV).
"""
import argparse
import csv
import math
import os
import re
import sys

AVG_RE = re.compile(r"AVERAGE PKA ENERGY\s*=\s*([-+0-9.Ee]+)")
SKIP_TITLES = ("#PKA", "#RECOIL", "#INPUT", "#OpenMC", "# TOTAL FLUX")
ELEM_PREFIX = "elemental recoil matrix of "
NUCL_PREFIX = "recoil matrix of "
NAN = float("nan")
LINE = "=" * 78


class UserError(Exception):
    pass


def die(msg):
    raise UserError(msg)


def ask(prompt):
    try:
        return input(prompt).strip()
    except EOFError:
        sys.exit("\nERROR: no answer (stdin closed). Use -k to run without questions.")
    except KeyboardInterrupt:
        sys.exit("\ninterrupted")


def retry(msg):
    print(f"  ERROR: {msg}\n  try again")


def isnum(x):
    return x == x and abs(x) != float("inf")


# ----------------------------------------------------------------------------- reading
def bin_key(lo, hi):
    """Recoil-group key, robust to the number of digits written (5 significant figures)."""
    return (float(f"{lo:.4e}"), float(f"{hi:.4e}"))


def parse_out(path):
    """dict title -> {'total', 'mean_calc', 'mean_printed', 'bins'}."""
    if not os.path.isfile(path):
        die(f"file not found: {path}")
    spectra = {}
    cur = None

    def close():
        if cur is None or cur["title"] is None or not cur["rows"]:
            return
        tot = sum(r for _, _, r in cur["rows"])
        num = sum(0.5 * (lo + hi) * r for lo, hi, r in cur["rows"])
        key = cur["title"]
        n = 2
        while key in spectra:
            key = f"{cur['title']} #{n}"
            n += 1
        spectra[key] = {
            "total": tot,
            "mean_calc": (num / tot * 1e6) if tot > 0 else NAN,   # MeV -> eV
            "mean_printed": cur["avg"],
            "bins": {bin_key(lo, hi): r for lo, hi, r in cur["rows"]},
        }

    with open(path, errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("### index"):
                close()
                parts = s.split()
                cur = {"title": None, "rows": [], "avg": NAN,
                       "is_flux": len(parts) > 2 and parts[2] == "0"}
                continue
            if cur is None or cur["is_flux"]:
                continue
            if s.startswith("#"):
                m = AVG_RE.search(s)
                if m:
                    cur["avg"] = float(m.group(1))
                elif cur["title"] is None and not s.startswith(SKIP_TITLES):
                    cur["title"] = " ".join(s.lstrip("#").split())
                continue
            parts = s.split()
            if len(parts) >= 3:
                try:
                    lo, hi, r = float(parts[0]), float(parts[1]), float(parts[2])
                except ValueError:
                    continue
                cur["rows"].append((lo, hi, r))
    close()
    if not spectra:
        die(f"no readable spectrum in {path}: is it a SPECTRA-PKA .out?")
    return spectra


# ----------------------------------------------------------------------------- species
def total_title(d):
    for t in d:
        tl = t.lower()
        if tl.startswith("total recoil matrix") and " of mt " not in tl and "#" not in t:
            return t
    return None


def species_titles(d, kind):
    """species name -> title, for 'e' (elements) or 'i' (isotopes); first occurrence only."""
    prefix = ELEM_PREFIX if kind == "e" else NUCL_PREFIX
    return {t[len(prefix):]: t for t in d if t.startswith(prefix) and "#" not in t}


def normalise(sp):
    """fe056, Fe-56 -> Fe56 ; fe -> Fe"""
    s = sp.strip().replace("-", "").replace("_", "")
    if s.lower() == "total":
        return "Total"
    m = re.fullmatch(r"([A-Za-z]{1,2})0*(\d{1,3}m?\d*)?", s)
    if not m:
        die(f"species not recognised: '{sp}' (use an element like Fe or an isotope like Fe56)")
    return m.group(1).capitalize() + (m.group(2) or "")


def pick_species(d1, d2, kind, wanted):
    """List of (name, title) present in both files; wanted = None -> all of them."""
    s1, s2 = species_titles(d1, kind), species_titles(d2, kind)
    common = {n: t for n, t in s1.items() if n in s2}
    if not common:
        what = "element" if kind == "e" else "isotope"
        die(f"no {what} spectra in common: were the runs done with do_global_sums=.t.?")
    if wanted is None:
        return list(common.items())
    lower = {n.lower(): n for n in common}
    out = []
    for w in wanted:
        n = normalise(w)
        if n == "Total":
            continue
        if n.lower() not in lower:
            die(f"'{w}' is not among the species in common. Available: {' '.join(sorted(common))}")
        out.append((lower[n.lower()], common[lower[n.lower()]]))
    if len({n for n, _ in out}) != len(out):
        die("repeated species")
    return out


# ----------------------------------------------------------------------------- questions
def interactive(d1, d2):
    while True:
        k = ask("Compare elements or isotopes? [e/i]: ").lower()
        if k not in ("e", "i"):
            retry("please answer e or i")
            continue
        try:
            avail = pick_species(d1, d2, k, None)
        except UserError as e:
            retry(str(e))
            continue
        names = sorted(n for n, _ in avail)
        what = "elements" if k == "e" else "isotopes"
        print(f"\n{what.capitalize()} in common ({len(names)}):")
        print("  " + " ".join(names))
        while True:
            a = ask(f"\n{what.capitalize()} to compare [Enter = all, b = back]: ")
            if a.lower() == "b":
                break
            try:
                return k, (pick_species(d1, d2, k, a.split()) if a else None)
            except UserError as e:
                retry(str(e))


# ----------------------------------------------------------------------------- numbers
def rel(a, b):
    """(a - b) / b ; nan if b is zero or not a number"""
    return (a - b) / b if b != 0.0 and isnum(b) and isnum(a) else NAN


def percentile(v, p):
    if not v:
        return NAN
    v = sorted(v)
    x = (len(v) - 1) * p / 100
    i = int(math.floor(x))
    f = x - i
    return v[i] if i + 1 >= len(v) else v[i] * (1 - f) + v[i + 1] * f


def group_ratios(b1, b2):
    return [b2[k] / b1[k] for k in b1.keys() & b2.keys() if b1[k] > 0 and b2[k] > 0]


def shape_diff(b1, b2, tot1, tot2):
    """Fraction of PKAs in different recoil groups: 0.5 * sum_k |g2_k/tot2 - g1_k/tot1|.
    0 = same shape, 1 = no overlap. Needs the same recoil grid (groups matched by energy)."""
    if tot1 <= 0 or tot2 <= 0:
        return NAN
    keys = b1.keys() | b2.keys()
    return 0.5 * sum(abs(b2.get(k, 0.0) / tot2 - b1.get(k, 0.0) / tot1) for k in keys)


def fmt(x, spec):
    return format(x, spec) if isnum(x) else "nan".rjust(len(format(1.0, spec)))


def plain_stats(vals):
    v = [x for x in vals if isnum(x)]
    if not v:
        return "no values"
    av = [abs(x) for x in v]
    return (f"mean {sum(v) / len(v):+.2e}   median {percentile(v, 50):+.2e}   "
            f"mean |d| {sum(av) / len(av):.2e}   max |d| {max(av):.2e}")


def weighted(vals, weights):
    pairs = [(x, w) for x, w in zip(vals, weights) if isnum(x) and isnum(w)]
    wt = sum(w for _, w in pairs)
    return sum(x * w for x, w in pairs) / wt if wt > 0 else NAN


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ref", help="reference .out")
    ap.add_argument("other", help=".out to compare with the reference")
    ap.add_argument("-k", "--kind", choices=["e", "i"],
                    help="e elements, i isotopes (Total is always included)")
    ap.add_argument("-s", "--species", nargs="+", help="species to compare (with -k e or -k i)")
    ap.add_argument("--emed", choices=["out", "calc", "stamp"], default="out",
                    help="out (= stamp): AVERAGE PKA ENERGY of the .out; calc: recomputed")
    ap.add_argument("--top", type=int, default=8)
    ap.add_argument("--min-frac", "--min-share", dest="min_share", type=float, default=1e-3)
    ap.add_argument("--min-total", type=float, default=0.0)
    ap.add_argument("--csv")
    a = ap.parse_args()

    d1, d2 = parse_out(a.ref), parse_out(a.other)
    n1, n2 = os.path.basename(a.ref), os.path.basename(a.other)
    if n1 == n2:
        n1, n2 = a.ref, a.other
    key = "mean_calc" if a.emed == "calc" else "mean_printed"
    for d, f in ((d1, a.ref), (d2, a.other)):
        if key == "mean_printed" and not any(isnum(v["mean_printed"]) for v in d.values()):
            die(f"no AVERAGE PKA ENERGY found in {f}: use --emed calc")

    # --- what to compare
    asking = a.kind is None
    if asking and a.species:
        die("-s needs -k e or -k i")
    if asking:
        if not sys.stdin.isatty():
            die("no -k given and no terminal to ask")
        kind, chosen = interactive(d1, d2)
    else:
        kind = a.kind
        chosen = pick_species(d1, d2, kind, a.species)

    t1, t2 = total_title(d1), total_title(d2)
    if t1 is None or t2 is None:
        die("Total spectrum ('total recoil matrix ...') missing in one of the files")
    chosen_all = (chosen is None) if asking else (a.species is None)
    if chosen is None:
        chosen = pick_species(d1, d2, kind, None)
    s2 = species_titles(d2, kind)
    pairs = [("Total", t1, t2)] + [(n, t, s2[n]) for n, t in chosen]

    tot_ref = d1[t1]["total"]
    rows = []
    for name, ta, tb in pairs:
        r, o = d1[ta], d2[tb]
        if name != "Total" and max(r["total"], o["total"]) < a.min_total:
            continue
        rows.append({
            "name": name, "tot1": r["total"], "tot2": o["total"],
            "share": r["total"] / tot_ref if tot_ref > 0 else NAN,
            "dtot": rel(o["total"], r["total"]),
            "E1": r[key], "E2": o[key], "dE": rel(o[key], r[key]),
            "dshape": shape_diff(r["bins"], o["bins"], r["total"], o["total"]),
        })
    total_row, sp_rows = rows[0], sorted(rows[1:], key=lambda x: -x["tot1"])
    rows = [total_row] + sp_rows
    what = {"e": "elements", "i": "isotopes"}[kind]

    # --- helpers for printing
    LIGHT = ("H", "He", "unknown")

    def element_of(name):
        m = re.match(r"[A-Za-z]+?(?=\d|$)", name)
        return m.group(0) if m else name

    def pc(x, w=8, sign=True):
        """percentage, switching to 3 significant digits when large"""
        if not isnum(x):
            return "-".rjust(w)
        v = 100 * x
        t = (f"{v:+.2f}" if sign else f"{v:.2f}") if abs(v) < 1000 else (f"{v:+.2e}" if sign else f"{v:.2e}")
        return (t + "%").rjust(w)

    def wt(x, w=8):
        """weight: percentage if >= 0.01 %, otherwise plain number"""
        if not isnum(x):
            return "-".rjust(w)
        return (f"{100 * x:.2f}%" if x >= 1e-4 else f"{x:.1e}").rjust(w)

    def sci(x, w=11):
        return (f"{x:.4e}" if isnum(x) else "-").rjust(w)

    Esrc = "AVERAGE PKA ENERGY of the .out" if key == "mean_printed" else "recomputed from the spectrum"
    label = {"e": "recoiling element", "i": "recoiling isotope"}[kind]

    # --- header and table
    print(f"\nPKA spectra by {label}: file 1 vs file 2")
    print(f"  1 = reference : {n1}")
    print(f"  2 = compared  : {n2}")
    print(f"  N = PKAs per second per atom of material    E = mean PKA energy ({Esrc})")
    print(f"  w = weight of the species = N1 / N1(Total)  d = (2 - 1) / 1    shape: see the user guide")
    wn = max([len(r["name"]) for r in rows] + [7])
    head = (f"{'species':<{wn}} {'w':>8}  {'N1 [1/s]':>11} {'N2 [1/s]':>11} {'dN':>8}"
            f"  {'E1 [eV]':>11} {'E2 [eV]':>11} {'dE':>8}  {'shape':>7}")
    print("\n" + head)
    for i, r in enumerate(rows):
        print(f"{r['name']:<{wn}} {wt(r['share'])}  {sci(r['tot1'])} {sci(r['tot2'])} {pc(r['dtot'])}"
              f"  {sci(r['E1'])} {sci(r['E2'])} {pc(r['dE'])}  {pc(r['dshape'], 7, False)}")
        if i == 0 and sp_rows:
            print("-" * len(head))

    # --- summary
    totE1 = d1[t1][key]
    tot_oth = d2[t2]["total"]
    print(f"\n{LINE}\n{'SUMMARY':^78}\n{LINE}")

    print("TOTAL of the material (H, He, unknown excluded)")
    print(f"  {'':18s}{'file 1':>12} {'file 2':>12} {'d':>9}")
    print(f"  {'N [1/s per atom]':<18s}{sci(total_row['tot1'], 12)} {sci(total_row['tot2'], 12)} {pc(total_row['dtot'], 9)}")
    print(f"  {'E [eV]':<18s}{sci(total_row['E1'], 12)} {sci(total_row['E2'], 12)} {pc(total_row['dE'], 9)}")
    print(f"  {'shape':<18s}{'':12s} {'':12s} {pc(total_row['dshape'], 9, False)}"
          "   (fraction of PKAs in different energy groups)")
    g = [abs(x - 1) for x in group_ratios(d1[t1]["bins"], d2[t2]["bins"])]
    if g:
        n = len(g)
        print(f"  energy group by group ({n} groups): median |d| {pc(percentile(g, 50), 0, False).strip()}, "
              f"|d| < 1% in {100 * sum(x < 1e-2 for x in g) / n:.0f}% of the groups, "
              f"> 10% in {100 * sum(x > 0.1 for x in g) / n:.0f}%")

    if sp_rows:
        # effect of each species on the change of the Total (species that are in the Total)
        s1, s2 = species_titles(d1, kind), species_titles(d2, kind)
        eff = []
        for nme in sorted(set(s1) | set(s2)):
            if element_of(nme) in LIGHT:
                continue
            if not chosen_all and nme not in {r["name"] for r in sp_rows}:
                continue
            b1 = d1[s1[nme]] if nme in s1 else None
            b2 = d2[s2[nme]] if nme in s2 else None
            v1 = b1["total"] if b1 else 0.0
            v2 = b2["total"] if b2 else 0.0
            e1 = b1[key] if b1 and isnum(b1[key]) else 0.0
            e2 = b2[key] if b2 and isnum(b2[key]) else 0.0
            w1, w2 = v1 / tot_ref, v2 / tot_oth
            row = next((r for r in sp_rows if r["name"] == nme), None)
            eff.append({"name": nme, "w": w1, "dN": row["dtot"] if row else NAN,
                        "dE": row["dE"] if row else NAN, "shape": row["dshape"] if row else NAN,
                        "eN": (v2 - v1) / tot_ref,
                        "eE": (0.5 * (w1 + w2) * (e2 - e1) + (w2 - w1) * (0.5 * (e1 + e2) - totE1)) / totE1,
                        "where": "" if (b1 and b2) else ("only in 1" if b1 else "only in 2")})
        eff.sort(key=lambda c: -abs(c["eN"]) - abs(c["eE"]))
        top, rest = eff[:a.top], eff[a.top:]

        print(f"\nCONTRIBUTIONS TO THE CHANGE OF THE TOTAL")
        print(f"  {'species':<9s}{'w':>8}  {'dN':>8}  {'effect':>8}   {'dE':>8}  {'effect':>8}   {'shape':>7}")
        for c in top:
            note = f"   ({c['where']})" if c["where"] else ""
            print(f"  {c['name']:<9s}{wt(c['w'])}  {pc(c['dN'])}  {pc(c['eN'])}   {pc(c['dE'])}  {pc(c['eE'])}"
                  f"   {pc(c['shape'], 7, False)}{note}")
        if rest:
            print(f"  {'others':<9s}{wt(sum(c['w'] for c in rest))}  {'':8s}  {pc(sum(c['eN'] for c in rest))}"
                  f"   {'':8s}  {pc(sum(c['eE'] for c in rest))}   ({len(rest)} species)")
        print(f"  {'sum':<9s}{'':8s}  {'':8s}  {pc(sum(c['eN'] for c in eff))}   {'':8s}  {pc(sum(c['eE'] for c in eff))}")
        print(f"  {'Total d':<9s}{'':8s}  {'':8s}  {pc(total_row['dtot'])}   {'':8s}  {pc(total_row['dE'])}")
        if not chosen_all:
            print("  (only the selected species: the sum need not match the Total d)")

        zero = [r for r in sp_rows if (r["tot1"] == 0) != (r["tot2"] == 0)]
        valid = [r for r in sp_rows if r not in zero]
        sig = [r for r in valid if isnum(r["share"]) and r["share"] >= a.min_share]
        ws = [r["share"] for r in valid]
        ks = (("dN", "dtot"), ("dE", "dE"), ("shape", "dshape"))
        print(f"\nSTATISTICS over the {what}  (weighted: all {len(valid)}, weight w;"
              f"  plain: the {len(sig)} with w >= {100 * a.min_share:g}%)")
        print(f"  {'':22s}{'dN':>9} {'dE':>9} {'shape':>9}")

        def line(lab, vals, sign=True):
            print(f"  {lab:<22s}" + " ".join(pc(v, 9, sign) for v in vals))
        line("weighted mean d", [weighted([r[k] for r in valid], ws) for _, k in ks[:2]] + [NAN])
        line("weighted mean |d|", [weighted([abs(r[k]) for r in valid if isnum(r[k])],
                                            [r["share"] for r in valid if isnum(r[k])]) for _, k in ks], False)
        if sig:
            cols = [[r[k] for r in sig if isnum(r[k])] for _, k in ks]
            line("mean d", [sum(v) / len(v) if v else NAN for v in cols[:2]] + [NAN])
            line("median d", [percentile(v, 50) for v in cols[:2]] + [NAN])
            line("max |d|", [max(map(abs, v)) if v else NAN for v in cols], False)
            for lab, k in ks:
                t = sorted((r for r in sig if isnum(r[k])), key=lambda r: -abs(r[k]))[:5]
                print(f"  largest |{lab}|{' ' * (6 - len(lab))}: " + ", ".join(
                    f"{r['name']} {pc(r[k], 0, lab != 'shape').strip()}" for r in t))

        same = [r["name"] for r in valid
                if isnum(r["dtot"]) and isnum(r["dE"]) and abs(r["dtot"]) < 1e-5 and abs(r["dE"]) < 1e-5]
        if same:
            print(f"\nIDENTICAL in the two files (|dN|, |dE| < 0.001%): {' '.join(same)}")

        minor = [r for r in valid if element_of(r["name"]) not in LIGHT and isnum(r["share"])
                 and r["share"] < a.min_share and isnum(r["dtot"])
                 and (abs(r["dtot"]) > 0.1 or (isnum(r["dE"]) and abs(r["dE"]) > 0.1))]
        only = [c for c in eff if c["where"]] if chosen_all else []
        if minor or zero or only:
            print(f"\nMINOR OR INCOMPLETE  (no weight on the Total; a large d usually means recoil data"
                  " missing in one library)")
            for r in sorted(minor, key=lambda r: -r["share"]):
                print(f"  {r['name']:<9s} w {wt(r['share'], 7)}   dN {pc(r['dtot'], 10)}   dE {pc(r['dE'], 10)}")
            for r in zero:
                print(f"  {r['name']:<9s} w {wt(r['share'], 7)}   zero in file {2 if r['tot2'] == 0 else 1}")
            for c in only:
                wv = c["w"] if c["where"] == "only in 1" else d2[s2[c["name"]]]["total"] / tot_oth
                print(f"  {c['name']:<9s} w {wt(wv, 7)}   {c['where']}")

        light = [r for r in sp_rows if element_of(r["name"]) in ("H", "He")]
        if light:
            print("\nH, He  (not in the Total; gas production)")
            for r in light:
                print(f"  {r['name']:<9s} w {wt(r['share'], 7)}   dN {pc(r['dtot'])}   dE {pc(r['dE'])}"
                      f"   shape {pc(r['dshape'], 7, False)}")

    if a.csv:
        with open(a.csv, "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["species", f"tot_ref [{n1}]", f"tot_oth [{n2}]", "PKAfrac", "dtot",
                         f"E_ref [{n1}] eV", f"E_oth [{n2}] eV", "dE", "dshape"])
            for r in rows:
                wr.writerow([r["name"], r["tot1"], r["tot2"], r["share"], r["dtot"],
                             r["E1"], r["E2"], r["dE"], r["dshape"]])
        print(f"\nCSV written: {a.csv}")


if __name__ == "__main__":
    try:
        main()
    except UserError as e:
        sys.exit(f"ERROR: {e}")
