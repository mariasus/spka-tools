#!/usr/bin/env bash
# =============================================================================
# njoy2spka.sh - build a SPECTRA-PKA library (.asc) from an ENDF library
#
# For each isotope and each temperature:
#   tape20 -> symbolic link to the ENDF file
#   NJOY (moder/reconr/broadr/thermr/groupr) with the template below
#   tape27 -> <isotope>.dat (GENDF)
#   gendf2spectrapka.py <isotope>.dat -> SPKA_<library>/<T>K/<isotope>.asc
#
# Usage:  njoy2spka.sh            (interactive, from any folder)
#
# Required in $PATH:
#   njoy                 (or environment variable NJOY_EXE=/path/to/njoy)
#   gendf2spectrapka.py  (with gendf.py in the same folder as the real file)
#   python3
# =============================================================================

set -u

# -----------------------------------------------------------------------------
# NJOY template. Placeholders replaced for each isotope/temperature:
#   @MAT@ @TEMP@ @IGN@ @IWT@ @NGR@ @ISO@ @LIB@
# Capture (3 102) must stay the LAST entry of card 9: if the first block of
# the .asc file were a vector, SPECTRA-PKA would stop reading the file.
# -----------------------------------------------------------------------------
read -r -d '' NJOY_TEMPLATE <<'EOF'
moder
20 -21

reconr
-21 -22
'PENDF @ISO@ from @LIB@ @NGR@ groups iwt @IWT@ @TEMP@K'
@MAT@ 1/
0.001  0.  0.005/
'PENDF @ISO@ from @LIB@'
0/

broadr
-21 -22 -23
@MAT@ 1/
0.001/
@TEMP@ /
0/

moder
-23 -25

thermr
0 -25 -35
0 @MAT@ 16 1 1 0 0 1 221 0
@TEMP@ /
0.001 4.000000

groupr
-21 -35 0 -26 0 0
@MAT@ @IGN@ 0 @IWT@ 1 1 1 1 0
'GENDF @ISO@ from @LIB@ @NGR@ groups iwt @IWT@ @TEMP@K'
@TEMP@  /
1.0e10/

21 /                            ! emitted protons
25 /                            ! emitted alphas
26 /                            ! residual nucleus (A>4) + target recoil
3 102 '(n,g) cross section'/    ! 1-D capture vector
0/

0/

moder
-26 27
stop
EOF

# -----------------------------------------------------------------------------
# Tables (from NJOY2016, groupr.f90)
# -----------------------------------------------------------------------------
declare -A IGN_DESC=(
  [2]="csewg 239"            [3]="lanl 30"             [4]="anl 27"
  [5]="rrd 50"               [6]="gam-i 68"            [7]="gam-ii 100"
  [8]="laser-thermos 35"     [9]="epri-cpm 69"         [10]="lanl 187"
  [11]="lanl 70"             [12]="sand-ii 620"        [13]="lanl 80"
  [14]="eurlib 100"          [15]="sand-iia 640"       [16]="vitamin-e 174"
  [17]="vitamin-j 175"       [18]="xmas nea-lanl 172"  [19]="ecco 33"
  [20]="ecco 1968"           [21]="tripoli 315"        [22]="xmas lwpc 172"
  [23]="vit-j lwpc 175"      [24]="shem cea 281"       [25]="shem epm 295"
  [26]="shem cea/epm 361"    [27]="shem epm 315"       [28]="rahab aecl 89"
  [29]="ccfe 660 (30 MeV)"   [30]="ukaea 1025 (30 MeV)" [31]="ukaea 1067 (200 MeV)"
  [32]="ukaea 1102 (1 GeV)"  [33]="ukaea 142 (200 MeV)" [34]="lanl 618"
  [35]="apollo 99"           [36]="ecco 1962"
)
# only iwt values that need no extra cards (8a-8d) in the template
declare -A IWT_DESC=(
  [2]="constant"
  [3]="1/E"
  [5]="epri-cell lwr"
  [6]="thermal -- 1/E -- fission + fusion"
  [7]="same as 6, T-dependent thermal part"
  [8]="thermal -- 1/E -- fast reactor -- fission + fusion"
  [9]="claw"
  [10]="claw, T-dependent thermal part"
  [11]="vitamin-e (ornl-5505)"
  [12]="vitamin-e, T-dependent thermal part"
)
SYMBOLS=(n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn
  Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd
  Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th
  Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og)

# -----------------------------------------------------------------------------
# Functions
# -----------------------------------------------------------------------------
die()  { echo; echo "ERROR: $*" >&2; exit 1; }
ask()  { local __v=$1 __p=$2 __d=${3:-} __a; read -e -r -p "$__p${__d:+ [$__d]}: " __a || die "no input"; printf -v "$__v" '%s' "${__a:-$__d}"; }
yesno(){ local a; while true; do read -r -p "$1 [y/n]: " a || die "no input"; case "${a,,}" in y|yes) return 0;; n|no) return 1;; esac; done; }
expand_path(){ local p=$1; p="${p/#\~/$HOME}"; printf '%s' "$p"; }

# Reads the MF1/MT451 header of an ENDF file.
# Prints "MAT ZA LISO" if the file is a valid ENDF file, nothing otherwise.
endf_header() {
  awk 'function num(s,  t){ t=s; gsub(/ /,"",t)
          if (t ~ /[0-9][+-][0-9]+$/) { sub(/[+-][0-9]+$/, "e&", t) }   # 2.605600+4 -> 2.605600e+4
          return t+0 }
       NR==2 { if (substr($0,71,5)!=" 1451") exit
               mat=substr($0,67,4)+0; za=num(substr($0,1,11)) }
       NR==3 { if (substr($0,71,5)!=" 1451") exit
               liso=substr($0,34,11)+0
               if (mat>0 && za>0) printf "%d %d %d\n", mat, za, liso
               exit }' "$1" 2>/dev/null
}

# Isotope name (Fe56, Co58m, Fe0 for a natural element) from ZA and LISO
iso_name() {
  local za=$1 liso=$2 z a s
  z=$(( za / 1000 )); a=$(( za % 1000 ))
  (( z >= 1 && z < ${#SYMBOLS[@]} )) || return 1
  s="${SYMBOLS[$z]}$a"
  (( liso == 1 )) && s+="m"
  (( liso > 1 ))  && s+="m$liso"
  printf '%s' "$s"
}

# Normalised key used to match the isotope list: lower case, leading zeros of A removed
# (Fe56, fe056, FE056 -> fe56; Fe-nat, Fenat, Fe0, Fe000 -> fe0; Co58m1 -> co58m)
iso_key() {
  local s=${1,,}
  s=${s//-/}; s=${s//_/}
  s=${s/nat/0}
  s=${s/%m1/m}
  if [[ $s =~ ^([a-z]+)0*([0-9]+)(m[0-9]*)?$ ]]; then
    printf '%s%s%s' "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}" "${BASH_REMATCH[3]}"
  else
    printf '%s' "$s"
  fi
}

# -----------------------------------------------------------------------------
# Tool check
# -----------------------------------------------------------------------------
NJOY_EXE=${NJOY_EXE:-$(command -v njoy || true)}
[[ -n "$NJOY_EXE" && -x "$NJOY_EXE" ]] || die "njoy not found in \$PATH (or set NJOY_EXE=/path/to/njoy)"
CONV=$(command -v gendf2spectrapka.py || true)
[[ -n "$CONV" ]] || die "gendf2spectrapka.py not found in \$PATH"
command -v python3 >/dev/null || die "python3 not found"
CONV_REAL=$(readlink -f "$CONV")
[[ -f "$(dirname "$CONV_REAL")/gendf.py" ]] || die "gendf.py not found next to $CONV_REAL"

echo "============================================================"
echo " ENDF -> NJOY -> SPECTRA-PKA"
echo "   njoy:      $NJOY_EXE"
echo "   converter: $CONV_REAL"
echo "============================================================"

# -----------------------------------------------------------------------------
# 1. Library folder
# -----------------------------------------------------------------------------
ask LIBDIR "ENDF library folder"
LIBDIR=$(expand_path "$LIBDIR")
[[ -d "$LIBDIR" ]] || die "folder not found: $LIBDIR"
LIBDIR=$(readlink -f "$LIBDIR")

declare -A FILE_OF MAT_OF NAME_OF
SKIPPED=()
NFILES=0
while IFS= read -r -d '' f; do
  NFILES=$((NFILES+1))
  hdr=$(endf_header "$f")
  if [[ -z "$hdr" ]]; then SKIPPED+=("$(basename "$f")  (not ENDF)"); continue; fi
  read -r mat za liso <<<"$hdr"
  if (( za < 1000 )); then SKIPPED+=("$(basename "$f")  (ENDF with Z=0, ZA=$za: neutron target, not processable)"); continue; fi
  name=$(iso_name "$za" "$liso") || { SKIPPED+=("$(basename "$f")  (ENDF with invalid ZA=$za)"); continue; }
  key=$(iso_key "$name")
  if [[ -n "${FILE_OF[$key]:-}" ]]; then
    die "isotope $name found twice: $(basename "${FILE_OF[$key]}") and $(basename "$f")"
  fi
  FILE_OF[$key]=$f; MAT_OF[$key]=$mat; NAME_OF[$key]=$name
done < <(find "$LIBDIR" -maxdepth 1 \( -type f -o -type l \) ! -name '.*' -print0 | sort -z)

(( NFILES > 0 )) || die "no files in $LIBDIR"
NENDF=${#FILE_OF[@]}
if (( ${#SKIPPED[@]} > 0 )); then
  echo
  echo "WARNING: ${#SKIPPED[@]} files skipped:"
  printf '   %s\n' "${SKIPPED[@]}"
  echo
fi
(( NENDF > 0 )) || die "no processable ENDF file in $LIBDIR"
echo "   $NENDF ENDF files found (out of $NFILES files in the folder)."

# -----------------------------------------------------------------------------
# 2. All isotopes or a list
# -----------------------------------------------------------------------------
SELECTED=()
if yesno "Process all $NENDF isotopes?"; then
  mapfile -t SELECTED < <(printf '%s\n' "${!FILE_OF[@]}" | sort -V)
else
  ask LISTIN "File with the list of isotopes, or isotope names (e.g. isotopes.txt  or  Fe56 Cr52)"
  LISTFILE=$(expand_path "$LISTIN")
  if [[ -f "$LISTFILE" ]]; then
    WORDS=$(sed 's/#.*//' "$LISTFILE" | tr -d '\r')
  else
    WORDS=$LISTIN
  fi
  MISSING=()
  declare -A SEEN=()
  for w in $WORDS; do
    k=$(iso_key "$w")
    [[ -n "${SEEN[$k]:-}" ]] && continue
    SEEN[$k]=1
    if [[ -n "${FILE_OF[$k]:-}" ]]; then SELECTED+=("$k"); else MISSING+=("$w"); fi
  done
  (( ${#SELECTED[@]} + ${#MISSING[@]} > 0 )) || die "no isotope given"
  if (( ${#MISSING[@]} > 0 )); then
    echo "   Isotopes in the list not found in the library: ${MISSING[*]}"
    (( ${#SELECTED[@]} > 0 )) || die "none of the isotopes in the list is in the library"
    yesno "Continue with the ${#SELECTED[@]} isotopes found?" || exit 1
  fi
fi
echo "   ${#SELECTED[@]} isotopes selected."

# -----------------------------------------------------------------------------
# 3. Temperatures
# -----------------------------------------------------------------------------
ask TEMPS_IN "Temperatures in K (separated by spaces)" "293.6"
TEMPS=()
for t in $TEMPS_IN; do
  [[ $t =~ ^[0-9]+([.][0-9]+)?$ ]] && awk -v t="$t" 'BEGIN{exit !(t>0)}' || die "invalid temperature: $t"
  TEMPS+=("$t")
done

# -----------------------------------------------------------------------------
# 4. iwt and ign
# -----------------------------------------------------------------------------
echo
echo "Weight functions (iwt) available with this template:"
for k in $(printf '%s\n' "${!IWT_DESC[@]}" | sort -n); do printf '   %3s  %s\n' "$k" "${IWT_DESC[$k]}"; done
ask IWT "iwt" "3"
[[ -n "${IWT_DESC[$IWT]:-}" ]] || die "iwt=$IWT not supported (iwt=1, 4, 0 and negative values need extra cards)"

echo
echo "Group structures (ign) of NJOY2016:"
for k in $(printf '%s\n' "${!IGN_DESC[@]}" | sort -n); do printf '   %3s  %s\n' "$k" "${IGN_DESC[$k]}"; done
ask IGN "ign" "30"
[[ -n "${IGN_DESC[$IGN]:-}" ]] || die "ign=$IGN not supported (ign=1, structure read from input, is not handled by the template)"
NGR=$(awk '{for(i=1;i<=NF;i++) if($i ~ /^[0-9]+$/){print $i; exit}}' <<<"${IGN_DESC[$IGN]#* }")

# -----------------------------------------------------------------------------
# 5. Library name and output folder
# -----------------------------------------------------------------------------
ask LIBNAME "Library name (folder SPKA_<name>)" "$(basename "$LIBDIR")"
LIBNAME=${LIBNAME// /_}
OUTROOT="$PWD/SPKA_$LIBNAME"

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------
echo
echo "------------------------------------------------------------"
echo " Library:       $LIBDIR"
echo " Isotopes:      ${#SELECTED[@]}"
echo " Temperatures:  ${TEMPS[*]} K"
echo " iwt:           $IWT  (${IWT_DESC[$IWT]})"
echo " ign:           $IGN  (${IGN_DESC[$IGN]})"
echo " Output:        $OUTROOT/<T>K/<isotope>.asc"
echo "------------------------------------------------------------"
if [[ -d "$OUTROOT" ]]; then
  echo " WARNING: $OUTROOT already exists; .asc files with the same name will be overwritten."
fi
yesno "Proceed?" || exit 0

# -----------------------------------------------------------------------------
# Run
# -----------------------------------------------------------------------------
mkdir -p "$OUTROOT" || die "cannot create $OUTROOT"
WORK=$(mktemp -d "$PWD/.njoy2spka_work.XXXXXX") || die "cannot create the work folder"
cleanup(){ rm -rf "$WORK"; }
trap cleanup EXIT
trap 'echo; echo "Interrupted."; [[ -n "${SET:-}" ]] && write_settings "INTERRUPTED at $(date '"'"'+%Y-%m-%d %H:%M:%S'"'"')"; exit 130' INT TERM

NJOY_VERSION=""
declare -A RESULT
NTOT=$(( ${#SELECTED[@]} * ${#TEMPS[@]} ))
N=0; NOK=0; NFAIL=0
T_START=$(date +%s)
DATE_START=$(date '+%Y-%m-%d %H:%M:%S')
if (( ${#TEMPS[@]} == 1 )); then
  mkdir -p "$OUTROOT/${TEMPS[0]}K"
  SET="$OUTROOT/${TEMPS[0]}K/settings.txt"
else
  SET="$OUTROOT/settings_$(printf '%sK_' "${TEMPS[@]}" | sed 's/_$//').txt"
fi

# -----------------------------------------------------------------------------
# Settings file: written before the first NJOY run, rewritten after every
# isotope and at the end, so it is complete even if the run is interrupted.
#   $1 = run status (RUNNING / INTERRUPTED / COMPLETED)
# -----------------------------------------------------------------------------
write_settings() {
  local T key st tm
{
  echo "SPECTRA-PKA library generated with njoy2spka.sh"
  echo "Run status:       $1"
  echo "Started:          $DATE_START"
  echo "Last update:      $(date '+%Y-%m-%d %H:%M:%S')"
  echo "User/host:        $(whoami)@$(hostname)"
  echo "ENDF library:     $LIBDIR"
  echo "Library name:     $LIBNAME"
  echo "NJOY:             $NJOY_EXE ${NJOY_VERSION:+($NJOY_VERSION)}"
  echo "Converter:        $CONV_REAL"
  echo
  echo "Temperatures (K): ${TEMPS[*]}"
  echo "iwt:              $IWT  (${IWT_DESC[$IWT]})"
  echo "ign:              $IGN  (${IGN_DESC[$IGN]})"
  echo "Groups:           $NGR"
  echo "sigma0:           1.0e10 (infinite dilution)"
  echo "groupr card 9:    21/ 25/ 26/ 3 102/"
  echo
  if (( ${#SKIPPED[@]} > 0 )); then
    echo "Files skipped in the library folder: ${#SKIPPED[@]}"
    printf '   %s\n' "${SKIPPED[@]}"
    echo
  fi
  echo "Isotopes processed: ${#SELECTED[@]} x ${#TEMPS[@]} temperatures = $NTOT  (done $((NOK+NFAIL)), ok $NOK, failed $NFAIL)"
  printf '%-8s %-6s %-9s %-24s %-8s %s\n' "isotope" "MAT" "T(K)" "status" "time" "ENDF file"
  for T in "${TEMPS[@]}"; do
    for key in "${SELECTED[@]}"; do
      IFS='|' read -r st tm <<<"${RESULT["$T|$key"]:-pending|-}"
      printf '%-8s %-6s %-9s %-24s %-8s %s\n' "${NAME_OF[$key]}" "${MAT_OF[$key]}" "$T" "$st" "$tm" "$(basename "${FILE_OF[$key]}")"
    done
    printf '\n'
  done
  echo
  echo "NJOY template used:"
  echo "-------------------"
  printf '%s\n' "$NJOY_TEMPLATE"
} > "$SET"
}

write_settings "RUNNING"
echo " Settings written to $SET"
echo

for T in "${TEMPS[@]}"; do
  OUTDIR="$OUTROOT/${T}K"
  mkdir -p "$OUTDIR"
  for key in "${SELECTED[@]}"; do
    N=$((N+1))
    iso=${NAME_OF[$key]}; mat=${MAT_OF[$key]}; src=${FILE_OF[$key]}
    printf '[%*d/%d] %-8s MAT %-5s %6sK ... ' ${#NTOT} "$N" "$NTOT" "$iso" "$mat" "$T"
    t0=$(date +%s)

    rm -rf "$WORK"/* 2>/dev/null
    ln -s "$src" "$WORK/tape20"
    inp="$WORK/input_$iso"
    s=$NJOY_TEMPLATE
    s=${s//@MAT@/$mat}; s=${s//@TEMP@/$T}; s=${s//@IGN@/$IGN}; s=${s//@IWT@/$IWT}
    s=${s//@NGR@/$NGR}; s=${s//@ISO@/$iso}; s=${s//@LIB@/$LIBNAME}
    printf '%s\n' "$s" > "$inp"

    status="ok"
    ( cd "$WORK" && "$NJOY_EXE" < "$inp" > njoy.stdout 2>&1 )
    rc=$?
    if [[ -z "$NJOY_VERSION" && -f "$WORK/output" ]]; then
      NJOY_VERSION=$(grep -m1 -i -o 'njoy[0-9 .]*[0-9]' "$WORK/output" || true)
    fi
    if (( rc != 0 )) || [[ ! -s "$WORK/tape27" ]] || grep -q '\*\*\*error' "$WORK/output" "$WORK/njoy.stdout" 2>/dev/null; then
      status="FAILED (njoy)"
    else
      mv "$WORK/tape27" "$WORK/$iso.dat"
      if ! python3 "$CONV_REAL" "$WORK/$iso.dat" "$OUTDIR/$iso.asc" > "$WORK/conv.log" 2>&1 \
         || [[ ! -s "$OUTDIR/$iso.asc" ]]; then
        status="FAILED (conversion)"
        rm -f "$OUTDIR/$iso.asc"
      fi
    fi

    dt=$(( $(date +%s) - t0 ))
    if [[ $status == ok ]]; then
      NOK=$((NOK+1)); echo "ok  ${dt}s"
    else
      NFAIL=$((NFAIL+1)); echo "$status  ${dt}s"
      mkdir -p "$OUTDIR/failed_logs"
      cp "$inp" "$OUTDIR/failed_logs/$iso.input"
      for f in output njoy.stdout conv.log; do
        [[ -f "$WORK/$f" ]] && cp "$WORK/$f" "$OUTDIR/failed_logs/$iso.$f"
      done
    fi
    RESULT["$T|$key"]="$status|${dt}s"
    write_settings "RUNNING"
  done
done

write_settings "COMPLETED"


echo
echo "============================================================"
echo " Done in $(( $(date +%s) - T_START )) s:  ok $NOK,  failed $NFAIL  (out of $NTOT)"
echo " Library:   $OUTROOT"
echo " Settings:  $SET"
(( NFAIL > 0 )) && echo " Logs of failed runs in $OUTROOT/<T>K/failed_logs/"
echo "============================================================"
