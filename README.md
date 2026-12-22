# spka-tools

Tools to prepare the input of [SPECTRA-PKA](https://github.com/fispact/SPECTRA-PKA) and to analyse its output. SPECTRA-PKA computes the energy spectra of the primary knock-on atoms (PKAs) produced in a material under neutron irradiation.

| Script | Task |
|---|---|
| `openmc2specter.py` | extracts the neutron flux from an OpenMC statepoint, normalises it to the real power and writes the flux file |
| `njoy2spka.sh` | builds a library of recoil cross sections (`.asc`) from a folder of ENDF files, using NJOY2016 |
| `gendf2spectrapka.py` | converts one GENDF file into an `.asc` file (called by `njoy2spka.sh`) |
| `gendf.py` | reads GENDF files (used by `gendf2spectrapka.py`) |
| `spka_compout.py` | compares the results of two SPECTRA-PKA calculations |
| `spka_plot.py` | plots PKA spectra from one or two SPECTRA-PKA calculations |

## Documentation

Requirements, options and a complete example are in the user guide: [spka_tools_guide.pdf](spka_tools_guide.pdf).

## Installation

```bash
git clone https://github.com/mariasus/spka-tools.git
chmod +x spka-tools/*.py spka-tools/*.sh
export PATH=$PWD/spka-tools:$PATH     # to make it permanent, add the full path in ~/.bashrc
```

The scripts need Python 3 with numpy and matplotlib. OpenMC, NJOY2016 and SPECTRA-PKA are installed separately (see the guide). Tested on Ubuntu 24.04.

## Usage

```bash
openmc2specter.py                         # flux file from an OpenMC statepoint (interactive)
njoy2spka.sh                              # recoil library from ENDF files (interactive)
spka_compout.py ref.out other.out -k e    # compare two calculations, by element
spka_plot.py run.out -s Fe Ni Cr --log    # plot the PKA spectra
```

## Citation

See "Cite this repository" on the GitHub page, or `CITATION.cff`.

## Licence

MIT, see [LICENSE](LICENSE). SPECTRA-PKA, NJOY2016 and OpenMC are separate codes with their own licences and are not included here.
