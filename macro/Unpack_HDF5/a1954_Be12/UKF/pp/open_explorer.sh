#!/usr/bin/env bash
# Rebuild a standalone browser explorer from the kinematics caches and open it in the
# WINDOWS browser. Use this when WSLg/X11 will not show ROOT GUI windows: Chrome runs
# natively on Windows, so nothing here depends on the X server.
#
#   ./open_explorer.sh          # 12Be(p,p')  -- default
#   ./open_explorer.sh pd       # 12Be(p,d)11Be
#   ./open_explorer.sh pt       # 12Be(p,t)10Be
#   ./open_explorer.sh ptsim    # 12Be(p,t): DATA (HDBSCAN) + DATA (TC), SAME runs 143-154, + SIMULATION
#                               # (g.s. = run 1, 3.368 = run 2, through the data chain), all GENFIT, 600 torr
#   ./open_explorer.sh ptlev    # 12Be(p,t), ALL 75 RUNS, GENFIT: TC + HDBSCAN + SIMULATION, opened on the
#                               # slow branch (KE 10-30, theta 25-42) where the 10Be levels separate
#   ./open_explorer.sh ptint    # 12Be(p,t), ALL 75 RUNS, GENFIT: TRACE-INTEGRAL triton gate (2026-12-20) + the
#                               # amplitude-gate data + SIMULATION, opened on the adopted fit cuts (theta_lab > 10)
#   NOOPEN=1 ./open_explorer.sh ...   # regenerate + stage only (then reload the tab)
#
# Each page carries BOTH fitters (UKF + GENFIT) and switches between them in-page.
# NOTE: `explorer.exe <file>` silently does nothing on this box -- launch the browser
# binary directly, as below.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CHAN="${1:-pp}"
WINHOME="/mnt/c/Users/$(ls /mnt/c/Users | grep -viE 'public|default|all users' | head -1)"
BROWSER="/mnt/c/Program Files/Google/Chrome/Application/chrome.exe"
[[ -x "$BROWSER" ]] || BROWSER="/mnt/c/Program Files (x86)/Microsoft/Edge/Application/msedge.exe"

# CACHE is the ex_Be12.C outTag actually on disk. GAS=600 (default) reads the 2026-09-25 refit at
# the REAL 600 torr (6.616e-5, ATTPC_H600torr): caches <chan>600_*, page *_600torr.html.
# GAS=300 reads the superseded 2026-08-25 300-torr rebuild: caches <chan>800_*, the old page names.
# Both used the IC 500-800 beam window + CATIMA.
# REF = reference levels of the RESIDUAL nucleus, drawn as kinematic loci on the page.
case "$CHAN" in
  pp) OUT="$HOME/a1954_Be12_pp_explorer.html"; TAG="12Be(p,p')";      MEJ=1.007825; MRES=12.026921
      CACHE=pp800; REF="0:g.s.,2.10:2+_1,4.56:,5.7:" ;;
  pd) OUT="$HOME/a1954_Be12_pd_explorer.html"; TAG="12Be(p,d)11Be";   MEJ=2.014102; MRES=11.021658
      CACHE=pd800; REF="0:g.s. 1/2+,0.320:1/2-,1.778:5/2+,2.654:3/2-,3.400:3/2-" ;;
  pt) OUT="$HOME/a1954_Be12_pt_explorer.html"; TAG="12Be(p,t)10Be";   MEJ=3.016049; MRES=10.013534
      CACHE=pt800; REF="0:g.s. 0+,3.368:2+_1,5.958:2+_2,6.179:0+_2,6.812:Sn,7.371:3-" ;;
  ptsim) OUT="$HOME/a1954_Be12_ptsim_explorer.html"; TAG="12Be(p,t)10Be data vs sim"; MEJ=3.016049; MRES=10.013534
      CACHE=pt800; REF="0:g.s. 0+,3.368:2+_1,5.958:2+_2,6.179:0+_2,6.812:Sn,7.371:3-" ;;
  ptlev) OUT="$HOME/a1954_Be12_pt_levels_explorer.html"; TAG="12Be(p,t)10Be 75 runs, slow branch"; MEJ=3.016049; MRES=10.013534
      CACHE=pt800; REF="0:g.s. 0+,3.368:2+_1,5.958:2+_2,6.179:0+_2,7.371:3-" ;;
  ptint) OUT="$HOME/a1954_Be12_pt_integral_explorer.html"; TAG="12Be(p,t)10Be 75 runs, integral gate"; MEJ=3.016049; MRES=10.013534
      CACHE=pt800; REF="0:g.s. 0+,3.368:2+_1,5.958:2+_2,6.179:0+_2,7.371:3-,7.542:2+,9.56:2+" ;;
  *)  echo "usage: $0 [pp|pd|pt|ptsim|ptlev|ptint]"; exit 1 ;;
esac
GAS="${GAS:-600}"
if [[ "$GAS" == 600 ]]; then CACHE="${CACHE%800}600"; OUT="${OUT%.html}_600torr.html"; TAG="$TAG 600 torr"; fi

set +u   # thisroot.sh reads unset vars
source "$HOME/fair_install/FairSoft/install/bin/thisroot.sh"
set -u

if [[ "$CHAN" == ptsim ]]; then
  # three GENFIT sets; the sim cache is built from ~/a1954_Be12_pt_sim/ana (2026-12-19), run 1 = g.s., 2 = 3.368
  root -b -l -q "$HERE/make_explorer_html.C(\"$HERE/plots/proton_kin_pt600hdb12_genfit.root\",\"$OUT\",\"$TAG\",155,12.026921,1.007825,$MEJ,$MRES,12,\"$REF\",\"$HERE/plots/proton_kin_pt600tc_genfit.root\",\"$HERE/plots/proton_kin_pt600sim_genfit.root\",\"data_hdbscan_12runs,data_tc_12runs,sim_gs1_3368run2\")"
elif [[ "$CHAN" == ptint ]]; then
  # the integral cache is written in the OLD z frame (vz - (zpad_run - 1000)), so vz>=0 and pivot 500 mean what they did
  root -b -l -q "$HERE/make_explorer_html.C(\"$HERE/plots/proton_kin_ptint_genfit.root\",\"$OUT\",\"$TAG\",155,12.026921,1.007825,$MEJ,$MRES,12,\"$REF\",\"$HERE/plots/proton_kin_pt600_genfit.root\",\"$HERE/plots/proton_kin_pt600sim_genfit.root\",\"data_integral_gate,data_amplitude_gate,sim_gs1_3368run2\")"
elif [[ "$CHAN" == ptlev ]]; then
  root -b -l -q "$HERE/make_explorer_html.C(\"$HERE/plots/proton_kin_pt600_genfit.root\",\"$OUT\",\"$TAG\",155,12.026921,1.007825,$MEJ,$MRES,12,\"$REF\",\"$HERE/plots/proton_kin_pt600tc75_genfit.root\",\"$HERE/plots/proton_kin_pt600sim_genfit.root\",\"data_hdbscan_75runs,data_tc_75runs,sim_gs1_3368run2\")"
else
root -b -l -q "$HERE/make_explorer_html.C(\"$HERE/plots/proton_kin_${CACHE}_ukf.root\",\"$OUT\",\"$TAG\",155,12.026921,1.007825,$MEJ,$MRES,12,\"$REF\",\"$HERE/plots/proton_kin_${CACHE}_genfit.root\")"
fi

# THE ENERGY CORRECTION IS A PATCH, NOT PART OF THE TEMPLATE. add_keoff.py adds the live KE
# offset (applied to the SAME ke in the cut, the theta correction, the maps and the kinematics),
# recolours the reference loci so more than two are visible on a heat map, and gives the
# Ex-vs-theta_cm panel its own zoom. It lives in a1975 and is deliberately NOT copied here --
# one copy, patched for every workspace. A page generated without this step is missing the
# control that says how large an energy bias would have to be to put the states on their lines.
KEOFF="$HERE/../../../a1975/UKF/pp/add_keoff.py"
if [[ -f "$KEOFF" ]]; then
  python3 "$KEOFF" "$OUT"
else
  echo "WARNING: $KEOFF not found -- page written WITHOUT the KE-offset control" >&2
fi

# VERTEX-DEPENDENT BEAM ENERGY knob (ebzOn/ebzSlope/ebzPivot), the same one-copy a1975 patch.
# Default slope = CATIMA 12Be 155 MeV in H2: 9.1 MeV/m at 600 torr, 4.5 at 300 (AtELossCATIMA,
# 2026-09-25). Sign checked on DATA: the (p,p') elastic peak RISES with vz (beam enters at low vz).
# 9.1 removes ~60 % of that drift; the (p,p') data would need ~14 MeV/m to go flat. Default OFF.
EBVZ="$HERE/../../../a1975/UKF/pp/add_ebvz.py"
if [[ "$GAS" == 600 ]]; then EBSL=9.1; else EBSL=4.5; fi
if [[ -f "$EBVZ" ]]; then
  python3 "$EBVZ" "$OUT" "$EBSL" "CATIMA 12Be in H2 $GAS torr: $EBSL MeV/m; (p,p') drift prefers ~14"
else
  echo "WARNING: $EBVZ not found -- page written WITHOUT the Ebeam(vz) control" >&2
fi

if [[ "$CHAN" == ptlev || "$CHAN" == ptint ]]; then
  THLO=24.5; [[ "$CHAN" == ptint ]] && THLO=10   # theta_lab > 10 adopted for the global fit (Yassid 2026-12-20)
  python3 - "$OUT" "$THLO" <<'PY'
import re,sys
p=sys.argv[1]; s=open(p).read()
for k,v in dict(thLo=float(sys.argv[2]),thHi=42,vzLo=0,kcDenom=-8700,ebzSlope=9.1,ebzPivot=500,keLo=10,keHi=30,exBins=160,fitLo=-1.25,fitHi=0.25,exLo=-4,exHi=12,thBins=300,thMin=15,thMax=45,
                keBins=200,keMin=0,keMax=40,cmBins=180,etExBins=160,vzBins=120,vzExBins=160,slBins=160).items():
    s,n=re.subn(r'(id="%s"[^>]*? value=")[^"]*'%k, r'\g<1>%s'%v, s); assert n==1,(k,n)
r='$("keHi").value = 1000; $("thHi").value = 180;'; assert s.count(r)==1
s=s.replace(r,'$("keHi").value = 30; $("thHi").value = 42;')
# best knobs at FIXED Ebeam 155 (unbinned fit, ~/a1954_Be12_finder_test/fit_corr2.C, 2026-12-19), opened ON
r='  syncKcSliders();\n  for (const id of IDS) DEFAULTS'; assert s.count(r)==1
s=s.replace(r,'  $("kcPivot").value = 35.6; $("kcOn").checked = true; $("ebzOn").checked = true;\n'+r)
open(p,'w').write(s)
PY
fi

# the browser cannot read \\wsl$ paths reliably -> stage on the Windows side
STAGE="$WINHOME/$(basename "$OUT")"
cp "$OUT" "$STAGE"
[[ -d "$WINHOME/Desktop" ]] && cp "$OUT" "$WINHOME/Desktop/"
WINPATH="$(wslpath -w "$STAGE" | sed 's|\\|/|g')"
[[ -n "${NOOPEN:-}" ]] && { echo "staged file:///$WINPATH (not opened)"; exit 0; }
echo "opening file:///$WINPATH"
nohup "$BROWSER" "file:///$WINPATH" >/dev/null 2>&1 &
sleep 2
tasklist.exe /FI "IMAGENAME eq $(basename "$BROWSER")" 2>/dev/null | tail -2
