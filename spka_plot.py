#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
spka_plot.py - plot PKA spectra from one or two SPECTRA-PKA .out files.

Usage:
  spka_plot.py Fe.out                         interactive: asks elements or isotopes,
                                               which ones, the representation, the
                                               y scale and the units
  spka_plot.py Fe.out -s Fe Ni Cr --rep 2     non-interactive
  spka_plot.py A.out B.out -s Total Fe Cr       compare two files (max 3 species)

Species are the RECOILING nuclides/elements, read from the sum spectra written
with do_global_sums=.t.:
  Total        "total recoil matrix ..."
  Fe, He       "elemental recoil matrix of Fe"    (element: letters only)
  Fe56, Mn55   "recoil matrix of Fe56"            (nuclide: letters + mass number)
Case, leading zeros and hyphens are ignored (fe056, Fe-56 and Fe56 are the same).

Total is always added.
One file : any number of species, one colour each; Total in black.
Two files: Total plus at most 3 species; one colour per file, one line style
           per species (Total: thick solid; then --, :, -.).

Representations (--rep, or asked in interactive mode):
  1  per eV         dN/dE = PKAs_g / (E_high - E_low)          independent of the grid
  2  per lethargy   E dN/dE = PKAs_g / ln(E_high / E_low)      area ~ number of PKAs
                                                               on a log x axis
  3  cumulative     fraction of PKAs with recoil energy > E    from 1 down to 0
  4  per group      PKAs column of the .out, as it is          depends on the grid
  5  all four, one PDF each
PKAs_g is the PKAs column of the .out = PKAs/s per atom of material in recoil group g (the .out calls it "per target atom").
Points are placed at the geometric centre of the group, sqrt(E_low * E_high); at E_low for
the cumulative plot.

To get PKAs/s/cm^3 (representations 1, 2, 4) it is multiplied by the atomic density N of the material
[atoms/cm^3], obtained in one of two ways:
  --xml PATH --material NAME   from an OpenMC materials.xml (needs openmc)
  --natoms N                   given directly
In interactive mode you can choose the materials.xml or no conversion; --natoms is only
available from the command line.
The figure is saved as PDF in the current directory.

Options:
  -s SPECIES ...   species to plot (skips the questions)
  --rep N          representation 1-5 (default 2)
  --log            log y axis (x is always log; asked in interactive mode;
                   ignored for the cumulative plot, which is linear)
  --xml/--material OpenMC materials.xml and material name   -> N
  --natoms N       atomic density [atoms/cm^3]
  --xmin/--xmax    x-axis limits in eV (default: xmin = 10 eV)
  --title T        plot title
  --labels L1 L2   legend labels of the two files (default: the part of the paths that differs)
  -o FILE          output file (default: <first .out>_<elements|isotopes|pka>_<rep>.pdf;
                   with --rep 5 the representation tag is added to FILE)
"""
import argparse
import os
import re
import sys

import numpy as np

# Tab completion of file/directory paths (and arrow-key history) in the questions
import glob
try:
    import readline

    def _complete_path(text, state):
        matches = glob.glob(os.path.expanduser(text) + "*")
        matches = [m + "/" if os.path.isdir(m) else m for m in sorted(matches)]
        return matches[state] if state < len(matches) else None

    readline.set_completer_delims(" \t\n;")
    if "libedit" in (readline.__doc__ or ""):    # macOS / some Python builds
        readline.parse_and_bind("bind ^I rl_complete")
    else:                                         # GNU readline (usual on Linux)
        readline.parse_and_bind("tab: complete")
    readline.set_completer(_complete_path)
except ImportError:          # no readline (e.g. Windows): no completion
    pass

SKIP = ("#PKA", "#RECOIL", "#INPUT", "#OpenMC", "# TOTAL FLUX")
LINESTYLES = ["-", "--", ":", "-."]      # Total first, then up to 3 species
# two files: one colour family per file (matplotlib Blues / Reds), darkest tone for
# Total, then lighter
FILE_SHADES = [["#08519c", "#3182bd", "#6baed6", "#9ecae1"],
               ["#a50f15", "#de2d26", "#fb6a4a", "#fc9272"]]
DEFAULT_TOP = 8          # species proposed when you just press Enter
ELEM_PREFIX = "elemental recoil matrix of "
NUCL_PREFIX = "recoil matrix of "
REPS = {1: "pereV", 2: "lethargy", 3: "cumulative", 4: "pergroup"}
DEFAULT_REP = 2


class UserError(Exception):
    """A problem with the input: fatal from the command line, retried in the questions."""


def die(msg):
    raise UserError(msg)


def ask(prompt):
    try:
        return input(prompt).strip()
    except EOFError:
        sys.exit("\nERROR: no answer given (stdin closed). Use -s to run non-interactively.")
    except KeyboardInterrupt:
        sys.exit("\ninterrupted")


def retry(msg):
    print(f"  ERROR: {msg}\n  try again")


# ----------------------------------------------------------------------------- reading
def read_out(path):
    """title -> array (E_low, E_high, PKAs) in MeV; only the first block per title."""
    if not os.path.isfile(path):
        die(f"file not found: {path}")
    blocks, title, rows, flux = {}, None, [], False

    def close():
        if title is not None and rows and title not in blocks:
            blocks[title] = np.array(rows)

    with open(path, errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("### index"):
                close()
                title, rows = None, []
                parts = s.split()
                flux = len(parts) > 2 and parts[2] == "0"
                continue
            if flux:
                continue
            if s.startswith("#"):
                if title is None and "AVERAGE" not in s and not s.startswith(SKIP):
                    title = " ".join(s.lstrip("#").split())
                continue
            p = s.split()
            if title is not None and len(p) >= 3:
                try:
                    rows.append([float(p[0]), float(p[1]), float(p[2])])
                except ValueError:
                    pass
    close()
    if not blocks:
        die(f"no readable spectrum in {path}: is it a SPECTRA-PKA .out?")
    return blocks


def available(blocks, kind):
    """Species of one kind ('elements' or 'isotopes'), sorted by integral (largest first)."""
    out = []
    for t, arr in blocks.items():
        if kind == "elements" and t.startswith(ELEM_PREFIX):
            out.append((arr[:, 2].sum(), t[len(ELEM_PREFIX):]))
        elif kind == "isotopes" and t.startswith(NUCL_PREFIX):
            out.append((arr[:, 2].sum(), t[len(NUCL_PREFIX):]))
    return [name for val, name in sorted(out, reverse=True) if val > 0]


def find_species(blocks, sp, path):
    """(title, data) of the sum spectrum for one species."""
    s = sp.strip().replace("-", "").replace("_", "")
    if s.lower() == "total":
        cands = [t for t in blocks if t.lower().startswith("total recoil matrix")
                 and " of mt " not in t.lower()]
        kind = "total recoil matrix"
    elif re.fullmatch(r"[A-Za-z]{1,2}", s):
        kind = ELEM_PREFIX + s
        cands = [t for t in blocks if t.lower() == kind.lower()]
    elif re.fullmatch(r"[A-Za-z]{1,2}0*\d{1,3}m?\d*", s):
        m = re.fullmatch(r"([A-Za-z]{1,2})0*(\d{1,3}m?\d*)", s)
        kind = NUCL_PREFIX + m.group(1) + m.group(2)
        cands = [t for t in blocks if t.lower() == kind.lower()]
    else:
        die(f"species not recognised: '{sp}' (use Total, an element like Fe or a nuclide like Fe56)")
    if not cands:
        avail = available(blocks, "elements") + available(blocks, "isotopes")
        hint = (" Available: " + " ".join(avail)) if avail else \
               " The file has no sum spectra: was the run done with do_global_sums=.t.?"
        die(f"'{kind}' not found in {path}.{hint}")
    return cands[0], blocks[cands[0]]


# ----------------------------------------------------------------------------- legend headers
class _Header:
    """Dummy legend handle: a column title drawn where the line sample would be."""
    def __init__(self, text):
        self.text = text


def _make_header_handler():
    from matplotlib.legend_handler import HandlerBase
    from matplotlib.text import Text

    class HeaderHandler(HandlerBase):
        def create_artists(self, legend, orig_handle, xdescent, ydescent,
                           width, height, fontsize, trans):
            return [Text(-xdescent, -ydescent + height / 2, orig_handle.text,
                         fontsize=fontsize, fontweight="bold",
                         ha="left", va="center", transform=trans)]
    return HeaderHandler()


def _HeaderHandler():
    return _make_header_handler()


# ----------------------------------------------------------------------------- representations
def transform(arr, rep, scale):
    """x [eV], y for one representation. arr = (E_low, E_high, PKAs) in MeV."""
    lo, hi, n = arr[:, 0] * 1e6, arr[:, 1] * 1e6, arr[:, 2]
    if rep == 3:
        tot = n.sum()
        if tot <= 0:
            return lo, np.zeros_like(lo)
        above = np.cumsum(n[::-1])[::-1] / tot      # PKAs in groups g..last
        return lo, above                            # fraction with E > E_low of g
    x = np.where(lo > 0, np.sqrt(np.clip(lo, 1e-300, None) * hi), 0.5 * hi)
    if rep == 1:
        y = n / (hi - lo)
    elif rep == 2:
        y = n / np.log(hi / np.clip(lo, 1e-300, None))
    else:
        y = n.copy()
    return x, y * scale


def ylabel_for(rep, natoms):
    per = r" cm$^{-3}$" if natoms else ""
    tgt = "" if natoms else " per atom of material"
    return {
        1: rf"PKAs s$^{{-1}}${per} eV$^{{-1}}${tgt}",
        2: rf"PKAs s$^{{-1}}${per} per unit lethargy{tgt}",
        3: r"Fraction of PKAs with recoil energy $>$ E",
        4: rf"PKAs s$^{{-1}}${per}{tgt}, per group",
    }[rep]


def ask_rep():
    print("\nSpectrum representation:")
    print("  [1] per eV          dN/dE                 (independent of the grid)")
    print("  [2] per lethargy    E dN/dE               (area ~ number of PKAs)")
    print("  [3] cumulative      fraction of PKAs with energy > E")
    print("  [4] per group       raw .out values       (depends on the grid)")
    print("  [5] all of the above, one PDF each")
    while True:
        c = ask(f"Choice [1-5, Enter = {DEFAULT_REP}]: ") or str(DEFAULT_REP)
        if c in ("1", "2", "3", "4", "5"):
            return int(c)
        print("  please answer 1, 2, 3, 4 or 5")


# ----------------------------------------------------------------------------- atomic density
def check_file(path, what):
    path = os.path.expanduser(path.strip().strip('"').strip("'"))
    if not os.path.isfile(path):
        die(f"{what} not found: {path}")
    return path


def openmc_materials(xml):
    try:
        import openmc
    except ImportError:
        die("openmc is not available in this Python: use --natoms instead")
    try:
        return list(openmc.Materials.from_xml(xml))
    except Exception as e:
        die(f"cannot read {xml} with openmc: {e}")


def natoms_openmc(xml, name, mats=None):
    mats = mats if mats is not None else openmc_materials(xml)
    found = [m for m in mats if m.name == name]
    if not found:
        names = " ".join(repr(m.name) for m in mats)
        die(f"material '{name}' not in {xml}. Materials: {names}")
    return sum(found[0].get_nuclide_atom_densities().values()) * 1e24



def ask_natoms():
    """Interactive choice of the y-axis units. Returns N [atoms/cm^3] or None.
    Any error brings you back to the question that caused it; an empty answer
    to a path or name question brings you back to this menu."""
    while True:
        print("\ny-axis units:")
        print("  [a] PKAs/s per atom of material (no conversion)")
        print("  [o] PKAs/s/cm^3, atomic density from an OpenMC materials.xml")
        c = ask("Choice [a/o, Enter = a]: ").lower() or "a"
        if c not in ("a", "o"):
            retry("please answer a or o")
            continue
        if c == "a":
            return None
        try:
            n = ask_natoms_openmc()
        except UserError as e:           # e.g. openmc not installed: back to the menu
            retry(str(e))
            continue
        if n is not None:
            return n                     # None = empty answer: back to the menu


def ask_path(prompt, what):
    """Ask a path until it exists. Empty answer -> None (go back)."""
    while True:
        a = ask(prompt + " [Enter = back]: ")
        if not a:
            return None
        try:
            return check_file(a, what)
        except UserError as e:
            retry(str(e))


def ask_natoms_openmc():
    while True:
        xml = ask_path("Path to materials.xml", "materials.xml")
        if xml is None:
            return None
        try:
            mats = openmc_materials(xml)
        except UserError as e:
            if "openmc is not available" in str(e):
                raise
            retry(str(e))
            continue
        names = [m.name for m in mats]
        if len(names) == 1:
            print(f"  only one material: '{names[0]}'")
            return natoms_openmc(xml, names[0], mats)
        print("  materials: " + " ".join(repr(n) for n in names))
        while True:
            name = ask("Material name [Enter = back]: ")
            if not name:
                break                    # back to the path question
            try:
                return natoms_openmc(xml, name, mats)
            except UserError as e:
                retry(str(e))



def short_labels(paths):
    """The part of two paths that differs, e.g. TENDL/Fe.out, JEFF/Fe.out -> TENDL, JEFF
    or Fe_293K.out, Fe_600K.out -> 293K, 600K."""
    toks = [[t for t in re.split(r"[/\\_.\-\s]+", os.path.splitext(os.path.abspath(p))[0]) if t]
            for p in paths]
    a, b = toks
    n = min(len(a), len(b))
    i = 0
    while i < n and a[i] == b[i]:
        i += 1
    j = 0
    while j < n - i and a[-1 - j] == b[-1 - j]:
        j += 1

    def unique_part(x, other):           # drop tokens shared with the other path and repeats
        out = []
        for t in x:
            if t not in other and t not in out:
                out.append(t)
        return "_".join(out)

    la = unique_part(a[i:len(a) - j], set(b)) or "_".join(a[i:len(a) - j])
    lb = unique_part(b[i:len(b) - j], set(a)) or "_".join(b[i:len(b) - j])
    if not la or not lb or la == lb:
        return [os.path.basename(p) for p in paths]
    return [la, lb]


# ----------------------------------------------------------------------------- questions
def check_species(species, data, files, nfiles):
    """Raise UserError if the species list cannot be plotted."""
    if nfiles == 2 and len([x for x in species if x.lower() != "total"]) > 3:
        die("with two files at most 3 species besides Total can be compared")
    if len(set(x.lower() for x in species)) != len(species):
        die("repeated species")
    for blocks, f in zip(data, files):
        for sp in species:
            find_species(blocks, sp, f)


def interactive(data, files, nfiles):
    """Ask elements/isotopes and which ones. Returns (species, kind).
    Typing b at the species question goes back to elements/isotopes."""
    while True:
        a = ask("Plot elements or isotopes? [e/i]: ").lower()
        if a in ("e", "el", "element", "elements"):
            kind = "elements"
        elif a in ("i", "is", "iso", "isotope", "isotopes"):
            kind = "isotopes"
        else:
            retry("please answer e or i")
            continue

        lists = [available(b, kind) for b in data]
        if nfiles == 2:
            common = set(lists[1])
            avail = [x for x in lists[0] if x in common]
        else:
            avail = lists[0]
        if not avail:
            retry(f"no {kind} spectra in {' / '.join(files)} "
                  "(was the run done with do_global_sums=.t.?)")
            continue

        maxn = 3 if nfiles == 2 else DEFAULT_TOP
        print(f"\nAvailable {kind} (largest integral first):")
        print("  " + " ".join(avail))
        if nfiles == 2:
            print("  (two files: at most 3; Total is always added)")
        default = avail[:maxn]
        while True:
            a = ask(f"\n{kind.capitalize()} to plot, space-separated "
                    f"[Enter = {' '.join(default)}, b = back]: ")
            if a.lower() == "b":
                species = None
                break
            species = a.split() if a else list(default)
            try:
                check_species(species, data, files, nfiles)
            except UserError as e:
                retry(str(e))
                continue
            break
        if species is not None:
            return species, kind


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+", help="one or two .out files")
    ap.add_argument("-s", "--species", nargs="+", help="Total, elements (Fe) or nuclides (Fe56)")
    ap.add_argument("--rep", type=int, choices=[1, 2, 3, 4, 5],
                    help="1 per eV, 2 per lethargy, 3 cumulative, 4 per group, 5 all")
    ap.add_argument("--log", action="store_true", help="log y axis (x is always log)")
    ap.add_argument("--natoms", type=float, help="atoms/cm^3 of the material, for PKAs/s/cm^3")
    ap.add_argument("--xml", help="OpenMC materials.xml (with --material)")
    ap.add_argument("--material", help="material name in the materials.xml")
    ap.add_argument("--xmin", type=float)
    ap.add_argument("--xmax", type=float)
    ap.add_argument("--title")
    ap.add_argument("--labels", nargs=2, metavar=("L1", "L2"),
                    help="legend labels of the two files (default: the part of the paths that differs)")
    ap.add_argument("-o", "--output")
    a = ap.parse_args()

    nfiles = len(a.files)
    if nfiles > 2:
        die("at most two .out files")
    if a.natoms is not None and a.natoms <= 0:
        die("--natoms must be positive")
    ways = sum([a.natoms is not None, bool(a.xml or a.material)])
    if ways > 1:
        die("give only one of --natoms, --xml/--material")
    if bool(a.xml) != bool(a.material):
        die("--xml and --material go together")

    data = [read_out(f) for f in a.files]
    names = [os.path.basename(f) for f in a.files]

    asking = not a.species
    if asking:
        if not sys.stdin.isatty():
            die("no species given and no terminal to ask: use -s")
        species, kind = interactive(data, a.files, nfiles)
    else:
        species, kind = list(a.species), "pka"

    if nfiles == 2:
        if a.labels:
            names = list(a.labels)
        else:
            names = short_labels(a.files)
            if asking:
                ans = ask(f"\nLegend labels for the two files [Enter = {names[0]} {names[1]}]: ")
                if ans:
                    if len(ans.split()) == 2:
                        names = ans.split()
                    else:
                        print("  two labels needed: using the default ones")

    rep = a.rep if a.rep is not None else (ask_rep() if asking else DEFAULT_REP)
    reps = [1, 2, 3, 4] if rep == 5 else [rep]
    needs_y = any(r != 3 for r in reps)          # cumulative: normalised, linear y

    log = a.log
    if asking and needs_y and not a.log:
        log = ask("Log y axis? [Y/n]: ").lower() not in ("n", "no")

    if a.natoms is not None:
        natoms = a.natoms
    elif a.xml:
        natoms = natoms_openmc(check_file(a.xml, "materials.xml"), a.material)
    elif asking and needs_y:
        natoms = ask_natoms()
    else:
        natoms = None
    if natoms is not None:
        print(f"atomic density: {natoms:.6e} atoms/cm^3")

    # Total always first (black with one file, thick solid with two)
    species = ["Total"] + [x for x in species if x.lower() != "total"]
    if nfiles == 2 and len(species) > 4:
        die("with two files at most 3 species besides Total can be compared")
    if len(set(x.lower() for x in species)) != len(species):
        die("repeated species")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    scale = natoms if natoms else 1.0
    base = names[0] if nfiles == 1 else f"{names[0]}  vs  {names[1]}"
    suffix = {"elements": " - elemental PKA spectra", "isotopes": " - isotopic PKA spectra"}
    stem = os.path.splitext(os.path.basename(a.files[0]))[0] + f"_{kind}"

    print()
    for r in reps:
        ylog = log and r != 3
        fig, ax = plt.subplots(figsize=(8, 5.5))
        nplotted = 0
        handles = [[], []]
        for k, (blocks, fname) in enumerate(zip(data, names)):
            for j, sp in enumerate(species):
                title, arr = find_species(blocks, sp, a.files[k])
                x, y = transform(arr, r, 1.0 if r == 3 else scale)
                m = (x > 0) & ((y > 0) if ylog else np.isfinite(y))
                x, y = x[m], y[m]
                if len(x) == 0:
                    die(f"spectrum '{title}' is empty in {fname}")
                label = "Total" if sp.lower() == "total" else sp
                if nfiles == 1:
                    if sp.lower() == "total":
                        ax.plot(x, y, label=label, lw=2.4, color="black")
                    else:
                        ax.plot(x, y, label=label, lw=1.4)
                else:
                    h, = ax.plot(x, y, label=label, color=FILE_SHADES[k][j],
                                 ls=LINESTYLES[j], lw=2.4 if j == 0 else 1.6)
                    handles[k].append(h)
                nplotted += 1

        ax.set_xscale("log")
        if ylog:
            ax.set_yscale("log")
        if r == 3:
            ax.set_ylim(0, 1.02)
        xmin = a.xmin if a.xmin is not None else 10.0
        ax.set_xlim(left=xmin, right=a.xmax)
        ax.set_xlabel("PKA recoil energy (eV)")
        ax.set_ylabel(ylabel_for(r, natoms))
        ax.set_title(a.title if a.title else base + suffix.get(kind, ""))
        ax.grid(True, which="both", alpha=0.25)
        if nfiles == 1:
            ax.legend(ncol=2, fontsize=9, framealpha=0.9)
        else:
            # one column per file, headed by its label (bold, aligned with the line
            # samples), species names below
            hs, ls, heads = [], [], []
            for k in range(2):
                heads.append(len(hs))
                hs.append(_Header(names[k]))
                ls.append(names[k])          # reserves the width; made invisible below
                hs += handles[k]
                ls += [h.get_label() for h in handles[k]]
            leg = ax.legend(hs, ls, ncol=2, fontsize=9, framealpha=0.9, handlelength=3.5,
                            handler_map={_Header: _HeaderHandler()})
            for i in heads:
                leg.get_texts()[i].set_alpha(0)
        fig.tight_layout()

        if a.output:
            root, ext = os.path.splitext(a.output)
            out = f"{root}_{REPS[r]}{ext or '.pdf'}" if len(reps) > 1 else a.output
        else:
            out = f"{stem}_{REPS[r]}.pdf"
        try:
            fig.savefig(out)
        except Exception as e:
            die(f"cannot write {out}: {e}")
        plt.close(fig)
        print(f"written {out}  ({nplotted} curves)")


if __name__ == "__main__":
    try:
        main()
    except UserError as e:
        sys.exit(f"ERROR: {e}")
