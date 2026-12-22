#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Convert an OpenMC neutron flux tally into a flux file in SPECTER format
ready for SPECTRA-PKA.

  - reads an OpenMC statepoint (default: the latest statepoint.*.h5 here);
  - normalises the flux to n/cm^2/s with a heating tally (source rate);
  - keeps the energy group structure of the EnergyFilter of the flux tally;
  - writes boundaries in MeV and flux per group (igroup=2).
 
Normalisation (track-length flux tally x_g in cm per source particle):

    S     = P / (H e)          source rate [1/s]
    phi_g = S x_g / V          flux in group g [n/cm^2/s]

  P  power deposited in the MODELLED geometry [W] (not the whole reactor):
     e.g. one pin of a core with N identical pins:  P = P_core / N;
     a model of height h with linear power q':      P = q' * h
  H  heating tally over the whole model [eV per source particle]
  e  1.602176634e-19 J/eV
  V  volume of the region scored by the flux tally [cm^3]

Every setting is asked interactively, with a default shown in [brackets]:
press Enter to accept it. Defaults can be changed from the command line;
use --batch to skip all questions.

In the SPECTRA-PKA input use  flux_norm_type=2  and  flux_rescale_value=1.0
(no rescaling: the flux is already normalised to the real power).
"""

import argparse
import ast
import glob
import operator
import os
import re
import sys

import numpy as np

EV_TO_J = 1.602176634e-19

# ======================================================================
# DEFAULTS
# ======================================================================
DEFAULTS = {
    "flux_tally": "flux spectrum",   # tally with EnergyFilter + score 'flux'
    "heat_tally": "heating global",  # tally with score 'heating' [eV/source]
    "output":     "flux_specter.dat",
    "plot":       "flux_spectrum.png",
}
# ======================================================================


class UserError(Exception):
    """Wrong input: the question is asked again, or the script stops with a message."""


# ---------------------------------------------------------------------- input

try:
    import readline
    _LIBEDIT = "libedit" in (readline.__doc__ or "")
    readline.parse_and_bind("bind ^I rl_complete" if _LIBEDIT
                            else "tab: complete")
    readline.set_completer_delims(" \t\n")
except ImportError:          # no tab completion, everything else works
    readline = None

_choices = []                # words offered by tab completion


def _completer(text, state):
    if _choices == "files":
        opts = glob.glob(os.path.expanduser(text) + "*")
        opts = [o + "/" if os.path.isdir(o) else o for o in opts]
    else:
        opts = [c for c in _choices if c.startswith(text)]
    return opts[state] if state < len(opts) else None


if readline:
    readline.set_completer(_completer)


def safe_eval(expr):
    """Number from a simple arithmetic expression, e.g. '37*234' or '4.8e8'."""
    ops = {ast.Add: operator.add, ast.Sub: operator.sub,
           ast.Mult: operator.mul, ast.Div: operator.truediv,
           ast.Pow: operator.pow, ast.USub: operator.neg}

    def ev(node):
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return node.value
        if isinstance(node, ast.BinOp) and type(node.op) in ops:
            return ops[type(node.op)](ev(node.left), ev(node.right))
        if isinstance(node, ast.UnaryOp) and type(node.op) in ops:
            return ops[type(node.op)](ev(node.operand))
        raise UserError(f"'{expr}' is not a number or a simple expression.")

    try:
        return float(ev(ast.parse(str(expr), mode="eval").body))
    except SyntaxError:
        raise UserError(f"'{expr}' is not a number or a simple expression.")


def ask(question, default, check, choices=(), batch=False):
    """Ask until check(answer) succeeds; Enter = default."""
    global _choices
    _choices = choices
    while True:
        if batch:
            ans = default
        else:
            try:
                ans = input(f"{question} [{default}]: ").strip() or default
            except EOFError:
                sys.exit("\nAborted.")
        try:
            return check(ans)
        except UserError as e:
            if batch:
                sys.exit(f"Error: {e}")
            print(f"  -> {e} Try again.")


def positive_number(ans):
    v = safe_eval(ans)
    if v <= 0:
        raise UserError("The value must be positive.")
    return v


# ---------------------------------------------------------------- statepoint

def find_latest_statepoint(folder="."):
    """statepoint.*.h5 with the highest batch number (ties: most recent)."""
    files = glob.glob(os.path.join(folder, "statepoint.*.h5"))
    if not files:
        return None

    def batch(fn):
        m = re.search(r"statepoint\.(\d+)\.h5$", os.path.basename(fn))
        return int(m.group(1)) if m else -1

    files.sort(key=lambda f: (batch(f), os.path.getmtime(f)))
    return files[-1]


def open_statepoint(path):
    import openmc
    path = os.path.expanduser(path)
    if not os.path.isfile(path):
        raise UserError(f"File '{path}' not found.")
    try:
        return openmc.StatePoint(path)
    except Exception as e:
        raise UserError(f"Cannot open '{path}' as a statepoint ({e}).")


def list_tallies(sp):
    print("\nTallies in the statepoint:")
    print(f"  {'id':>4}  {'name':<28} {'scores':<22} filters")
    for tid, t in sorted(sp.tallies.items()):
        filt = ", ".join(type(f).__name__.replace("Filter", "")
                         + f"({f.num_bins})" for f in t.filters)
        print(f"  {tid:>4}  {(t.name or '-'):<28} {', '.join(t.scores):<22} {filt}")
    print()


def get_tally(sp, name, score):
    try:
        t = sp.get_tally(name=name)
    except LookupError:
        raise UserError(f"No tally named '{name}'.")
    if score not in t.scores:
        raise UserError(f"Tally '{name}' has no score '{score}' "
                        f"(scores: {', '.join(t.scores)}).")
    return t


def flux_from_tally(ft):
    """(edges_eV[G+1] increasing, flux_per_group[G], rel_err[G])."""
    import openmc
    ef = next((f for f in ft.filters if isinstance(f, openmc.EnergyFilter)), None)
    if ef is None:
        raise UserError(f"Tally '{ft.name}' has no EnergyFilter.")
    mean = ft.get_values(scores=["flux"]).ravel()
    relerr = ft.get_values(scores=["flux"], value="rel_err").ravel()
    if mean.size != ef.num_bins:
        raise UserError(f"Tally '{ft.name}' has {mean.size} values but "
                        f"{ef.num_bins} energy bins: apart from the EnergyFilter "
                        f"it may only have single-bin filters.")
    bins = np.asarray(ef.bins)                       # (G, 2): [E_low, E_high] eV
    edges_eV = np.append(bins[:, 0], bins[-1, 1])
    return edges_eV, mean, relerr


def heating_per_source(ht):
    """Total heating [eV/source]."""
    v = ht.get_values(scores=["heating"]).ravel()
    if v.size != 1:
        raise UserError(f"Tally '{ht.name}' has {v.size} bins: "
                        f"a single-bin heating tally is needed.")
    if v[0] <= 0:
        raise UserError(f"Tally '{ht.name}' has zero or negative heating.")
    return float(v[0])

# -------------------------------------------------------------------- output

def write_specter(filename, edges_MeV, flux, title):
    """SPECTER: title / itype isigma igroup ipka acnm irrtime / G ksail /
    boundaries / fluxes."""
    G = flux.size
    ksail = -1   # no covariance
    with open(filename, "w") as f:
        f.write(title + "\n")
        f.write("2 0 2 0 1.0 1.0\n")          # igroup=2 -> n/s/cm2 per group
        f.write(f"{G} {ksail}\n")
        for e in edges_MeV:                    # G+1 boundaries, MeV, increasing
            f.write(f"{e:.8E}\n")
        for v in flux:                         # G flux values
            f.write(f"{v:.8E}\n")


def plot_spectrum(edges_eV, flux, pngfile):
    """Two panels: flux per unit lethargy and flux per unit energy."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    du = np.log(edges_eV[1:] / edges_eV[:-1])
    Emid = np.sqrt(edges_eV[1:] * edges_eV[:-1])
    m = flux > 0

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    ax1.step(Emid[m], (flux / du)[m], where="mid", lw=1.3, c="darkblue")
    ax1.set_xscale("log")
    ax1.set_ylabel(r"Flux per unit lethargy (n cm$^{-2}$ s$^{-1}$)")
    ax1.grid(True, which="both", alpha=0.3)
    
    dE = np.diff(edges_eV)
    ax2.step(Emid[m], (flux / dE)[m], where="mid", lw=1.3, c="firebrick")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel("Neutron energy (eV)")
    ax2.set_ylabel(r"Flux per unit energy (n cm$^{-2}$ s$^{-1}$ eV$^{-1}$)")
    ax2.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(pngfile, dpi=160)
    plt.close(fig)


def output_path(ans):
    d = os.path.dirname(os.path.expanduser(ans)) or "."
    if not os.path.isdir(d):
        raise UserError(f"Folder '{d}' does not exist.")
    return os.path.expanduser(ans)


# ---------------------------------------------------------------------- main

def main():
    p = argparse.ArgumentParser(
        description="OpenMC flux tally -> SPECTER flux file for SPECTRA-PKA.",
        epilog="Every option is only a default for the interactive questions, "
               "unless --batch is given.")
    p.add_argument("-s", "--statepoint", help="statepoint file "
                   "(default: latest statepoint.*.h5 in this folder)")
    p.add_argument("--flux-tally", default=DEFAULTS["flux_tally"],
                   help="name of the flux tally (default: %(default)s)")
    p.add_argument("--heat-tally", default=DEFAULTS["heat_tally"],
                   help="name of the heating tally (default: %(default)s)")
    p.add_argument("-P", "--power", default="",
                    help="power of the modelled geometry [W]; expressions allowed, "
                    "e.g. '150*70' (linear power [W/cm] x height [cm])")                 
    p.add_argument("-V", "--volume", default="",
                   help="volume of the region scored by the flux tally [cm^3]")
    p.add_argument("-o", "--output", default=DEFAULTS["output"],
                   help="output flux file (default: %(default)s)")
    p.add_argument("--plot", default=DEFAULTS["plot"],
                    help="PNG file, 'none' for no plot")
    p.add_argument("-b", "--batch", action="store_true",
                   help="no questions, use the defaults/options")
    args = p.parse_args()
    B = args.batch

    # statepoint
    sp_default = args.statepoint or find_latest_statepoint(".") or ""
    sp_path = [""]

    def check_sp(a):
        sp_path[0] = a
        return open_statepoint(a)

    sp = ask("Statepoint file", sp_default, check_sp, "files", B)
    names = [t.name for t in sp.tallies.values() if t.name]
    if not B:
        list_tallies(sp)

    # tallies
    ft = ask("Flux tally name", args.flux_tally,
             lambda a: get_tally(sp, a, "flux"), names, B)
    edges_eV, flux_raw, relerr = flux_from_tally(ft)
    ht = ask("Heating tally name", args.heat_tally,
             lambda a: get_tally(sp, a, "heating"), names, B)
    H_eV = heating_per_source(ht)

    # normalisation
    if B and not args.power:
        sys.exit("Error: give the power of the modelled geometry with -P.")
    power = ask("Power of the modelled geometry [W]", args.power, positive_number, batch=B)
    if B and not args.volume:
        sys.exit("Error: give the volume with -V.")
    vol = ask("Volume of the tallied region [cm^3]", args.volume, positive_number, batch=B)

    # output files
    out = ask("Output SPECTER file", args.output, output_path, "files", B)
    png = ask("Plot file ('none' for no plot)", args.plot,
              lambda a: a if a.lower() == "none" else output_path(a),
              "files", B)

    # flux [particle-cm/source] -> [n/cm^2/s]
    src_rate = power / (H_eV * EV_TO_J)          # [source/s]
    flux = flux_raw * src_rate / vol
    edges_MeV = edges_eV * 1.0e-6

    write_specter(out, edges_MeV, flux,
                  f"OpenMC flux [n/s/cm2] -> SPECTER ({os.path.basename(sp_path[0])}, "
                  f"tally '{ft.name}', P={power:.6e} W, V={vol:.6e} cm3)")
    if png.lower() != "none":
        plot_spectrum(edges_eV, flux, png)

    nz = np.nonzero(flux)[0]
    print("\nSummary")
    print(f"  Model power      : {power:.6e} W")
    print(f"  Heating          : {H_eV:.6e} eV/source")
    print(f"  Source rate      : {src_rate:.6e} source/s")
    print(f"  Tallied volume   : {vol:.6e} cm^3")
    print(f"  Groups           : {flux.size}  (non-zero: {nz.size})")
    print(f"  Energy range     : {edges_MeV[0]:.3e} .. {edges_MeV[-1]:.3e} MeV")
    print(f"  Total flux       : {flux.sum():.6e} n/cm^2/s")
    if nz.size:
        print(f"  Mean rel. error      : {relerr[nz].mean() * 100:.2f} %")
        print(f"  Flux-weighted error  : {np.average(relerr[nz], weights=flux[nz]) * 100:.2f} %")
        good = (flux > 0) & (relerr < 0.05)
        fraction = flux[good].sum() / flux.sum()
        print(f"  Flux with error < 5% : {fraction * 100:.2f} %")
        # Statistical quality for fast neutrons (E > 100 keV)
        fast = (edges_eV[:-1] >= 1e5) & (flux > 0)
        good_fast = fast & (relerr < 0.05)

        if np.any(fast):
            fraction_fast = flux[good_fast].sum() / flux[fast].sum()
            print(f"  Fast flux (E > 100 keV) with error < 5% : {fraction_fast * 100:.2f} %")
    print(f"  Written          : {out}" + ("" if png.lower() == "none" else f", {png}"))

if __name__ == "__main__":
    try:
        main()
    except UserError as e:
        sys.exit(f"Error: {e}")
