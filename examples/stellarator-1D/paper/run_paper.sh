#!/usr/bin/env bash
# Run every simulation behind the paper "Binormal ExB drift in a 1D model of
# the W7-X island scrape-off layer".
#
# Usage: ./run_paper.sh /path/to/hermes-3 OUT_DIR [STEP ...]
#
# Steps (default: all, in this order), with the run time measured on a
# 2-core cloud machine (runs are serial; about 80 minutes in total):
#   isothermal   section 5.1, figures 2 and 3        12 runs, 21 min
#   pressure     section 5.2 and the power scan       11 runs, 26 min
#   fullsheath   section 5.2, full sheath, 400 cells   2 runs, 10 min   needs PETSc
#   recycling    section 5.3                          13 runs,  8 min   needs PETSc
#   sheath       section 5.4, sheath-potential drift  12 runs,  6 min   needs PETSc
#   weak         section 6.1, weak drifts at R = 0.98  2 runs, <1 min   needs PETSc
#   viscosity    section 6.2, ion viscosity            1 run,  <1 min
#   detachment   section 5.5                          10 runs,  8 min   needs PETSc
# sheath, weak and viscosity start from runs of recycling.
#
# Each run directory gets a complete BOUT.inp (made by mkrun.py), so any run
# can be repeated with `hermes-3 -d DIR` (add `restart` if DIR/restart_from
# exists). Finished runs are skipped, so the script can be stopped and
# started again. Afterwards, `python3 paper_tables.py OUT_DIR` prints the
# numbers in the paper's tables.

set -euo pipefail

HERMES=$(realpath "${1:?Usage: $0 /path/to/hermes-3 OUT_DIR [STEP ...]}")
OUT=${2:?Usage: $0 /path/to/hermes-3 OUT_DIR [STEP ...]}
shift 2
STEPS=${*:-isothermal pressure fullsheath recycling sheath weak viscosity detachment}

HERE=$(cd "$(dirname "$0")" && pwd)
EX=$(cd "$HERE/.." && pwd)
ISO=$EX/kriete-exb-drift
PRE=$EX/kriete-exb-drift-pressure
REC=$EX/kriete-exb-drift-recycling
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

# Options unused by a particular run (CVODE settings under Newton, vE in
# sheath mode) are not an error
LAX="input:error_on_unused_options=false"

mk() { python3 "$HERE/mkrun.py" "$OUT/$1" "${@:2}"; }

# run NAME: run (or restart) the case in OUT/NAME unless it has finished
run() {
  local dir="$OUT/$1" flags=""
  if [ -f "$dir/finished" ]; then
    echo "  $1: done before, skipped"
    return
  fi
  [ -f "$dir/restart_from" ] && flags="restart"
  echo "  $1: running"
  local start=$SECONDS
  if (cd "$dir" && "$HERMES" -d . $flags > run.log 2>&1); then
    echo "$((SECONDS - start)) s" > "$dir/finished"
    echo "  $1: finished in $((SECONDS - start)) s"
  else
    echo "  $1: FAILED, see $dir/run.log"
    return 1
  fi
}

# case NAME SOURCE [mkrun options]: make and run, unless finished
case_() {
  local name=$1
  shift
  if [ ! -f "$OUT/$name/finished" ]; then
    mk "$name" "$@"
  fi
  run "$name"
}

for step in $STEPS; do
  echo "== $step"
  case $step in

  isothermal)
    # gamma scan, 200 cells (I_g025 is also used by the synthetic diagnostic)
    case_ I_g025 "$ISO" kriete:gamma=0.25
    for g in 0.5 0.6 0.75 0.9 1.0 1.5 2.0; do
      case_ iso_g$g "$ISO" kriete:gamma=$g nout=100
    done
    # Resolution: gamma = 0.25 (table in section 5.1) and gamma = 0.9
    for ny in 100 400 800; do
      case_ iso_g0.25_ny$ny "$ISO" kriete:gamma=0.25 mesh:ny=$ny
    done
    case_ iso_g0.9_ny400 "$ISO" kriete:gamma=0.9 mesh:ny=400 nout=100
    ;;

  pressure)
    # Constant drift: 0, 66 and 132 m/s in the paper; 33, 99, 165 for the
    # synthetic diagnostic
    for v in 0 33 66 99 132 165; do
      case_ P_vE$v "$PRE" drift:vE=$v
    done
    # Power scan with constant drift and with the sheath-potential drift
    # (lambda = 1.136 m gives 66 m/s at the reference power)
    for p in half:3e7 double:1.2e8; do
      name=${p%%:*}
      flux=${p##*:}
      case_ P_${name}_const "$PRE" drift:vE=66 Pi:powerflux=$flux Pe:powerflux=$flux
      case_ P_${name}_sheath "$PRE" $LAX drift:vE=66 Pi:powerflux=$flux Pe:powerflux=$flux \
        binormal_exb_drift:vE= binormal_exb_drift:vE_mode=sheath \
        binormal_exb_drift:potential_decay_length=1.136
    done
    case_ P_ref_sheath "$PRE" $LAX drift:vE=66 binormal_exb_drift:vE= \
      binormal_exb_drift:vE_mode=sheath binormal_exb_drift:potential_decay_length=1.136
    ;;

  fullsheath)
    # Full sheath model (sheath_boundary) at 400 cells: CVODE does not settle;
    # Newton from the CVODE state
    if [ ! -f "$OUT/F_vE66_ny400_cvode/finished" ]; then
      mk F_vE66_ny400_cvode "$PRE" drift:vE=66 mesh:ny=400
      sed -i 's/sheath_boundary_simple/sheath_boundary/g' "$OUT/F_vE66_ny400_cvode/BOUT.inp"
    fi
    run F_vE66_ny400_cvode
    case_ F_vE66_ny400 "$OUT/F_vE66_ny400_cvode" --restart "$OUT/F_vE66_ny400_cvode" \
      --newton $LAX nout=20 timestep=2e7
    ;;

  recycling)
    # Scans in R at fixed core source and power, each R restarted from the
    # previous one. CVODE (60 outputs of 5e6/Omega_ci) where it works, Newton
    # (20 outputs of 2e7/Omega_ci) where CVODE stalls.
    for v in 0 6.6 66; do
      case_ R_vE${v}_R090 "$REC" drift:vE=$v
      case_ R_vE${v}_R095 "$OUT/R_vE${v}_R090" --restart "$OUT/R_vE${v}_R090" \
        d+:target_recycle_multiplier=0.95 nout=60 timestep=5e6
      prev=R_vE${v}_R095
      for r in 097 098; do
        if [ "$v" = 66 ]; then
          case_ R_vE${v}_R$r "$OUT/$prev" --restart "$OUT/$prev" \
            d+:target_recycle_multiplier=0.${r:1} nout=60 timestep=5e6
        else
          case_ R_vE${v}_R$r "$OUT/$prev" --restart "$OUT/$prev" --newton $LAX \
            d+:target_recycle_multiplier=0.${r:1} nout=20 timestep=2e7
        fi
        prev=R_vE${v}_R$r
      done
    done
    # R = 0.99 without drift (Newton)
    case_ R_vE0_R099 "$OUT/R_vE0_R098" --restart "$OUT/R_vE0_R098" \
      d+:target_recycle_multiplier=0.99
    ;;

  sheath)
    # v_E from the sheath potential: mean of the two targets (S_), lower
    # target (SL_) and upper target (SU_), each lambda chosen to give 66 m/s
    # at R = 0.9. R = 0.9 with CVODE from the constant-drift state, then Newton.
    for spec in S:mean:1.439 SL:lower:2.111 SU:upper:0.768; do
      IFS=: read -r tag pot lambda <<< "$spec"
      case_ ${tag}_R090 "$OUT/R_vE66_R090" --restart "$OUT/R_vE66_R090" $LAX \
        binormal_exb_drift:vE= binormal_exb_drift:vE_mode=sheath \
        binormal_exb_drift:potential_decay_length=$lambda \
        binormal_exb_drift:sheath_potential=$pot nout=60 timestep=5e6
      prev=${tag}_R090
      for r in 095 097 098; do
        case_ ${tag}_R$r "$OUT/$prev" --restart "$OUT/$prev" --newton \
          d+:target_recycle_multiplier=0.${r:1} nout=20 timestep=2e7
        prev=${tag}_R$r
      done
    done
    ;;

  weak)
    # Weak constant drifts at R = 0.98, from the no-drift state (Newton)
    for v in 0.66 2; do
      case_ R_vE${v}_R098 "$OUT/R_vE0_R098" --restart "$OUT/R_vE0_R098" drift:vE=$v
    done
    ;;

  viscosity)
    # Ion viscosity added to R = 0.9, v_E = 66 m/s (section 6.2)
    case_ R_vE66_R090_visc "$OUT/R_vE66_R090" --restart "$OUT/R_vE66_R090" \
      hermes:+components=braginskii_ion_viscosity braginskii_ion_viscosity:diagnose=false \
      nout=60 timestep=5e6
    ;;

  detachment)
    # All ions recycled (R = 1), atoms pumped within 5 cm of the targets
    # (residence time 1 ms), 2% nitrogen, v_E = 66 m/s. Open loop: the core
    # particle source scaled by 1 to 8 (Newton, each from the previous one)
    DET="d+:target_recycle_multiplier=1 d:type=evolve_density,evolve_momentum,evolve_pressure,noflow_boundary,simple_pump
         d:residence_time=1e-3 d:sink_shape=H(abs(mesh:ypol)-0.45)
         hermes:+components=fixed_fraction_nitrogen fixed_fraction_nitrogen:fraction=0.02
         fixed_fraction_nitrogen:diagnose=true"
    # shellcheck disable=SC2086
    case_ D_x1_cvode "$REC" drift:vE=66 $DET
    case_ D_x1 "$OUT/D_x1_cvode" --restart "$OUT/D_x1_cvode" --newton $LAX nout=20 timestep=2e7
    prev=D_x1
    for k in 2 3 4 5 6 8; do
      case_ D_x$k "$OUT/$prev" --restart "$OUT/$prev" "Nd+:flux=$k * 2e23"
      prev=D_x$k
    done
    # Closed loop: the detachment controller sets the core source to hold the
    # region below 5 eV at the upper target at 300 m and at 150 m (CVODE,
    # from the base state, 1.5 s)
    for set in 300 150; do
      case_ D_ctrl$set "$OUT/D_x1_cvode" --restart "$OUT/D_x1_cvode" --cvode \
        "hermes:+components=detachment_controller" \
        "Nd+:source=" "Nd+:source_shape=flux / mesh:source_length * mesh:in_source" \
        detachment_controller:detachment_front_setpoint=$set \
        detachment_controller:actuator=particles \
        detachment_controller:species_for_source_shape=d+ \
        detachment_controller:species_list=d+ \
        detachment_controller:scaling_factors_list=1.0 \
        detachment_controller:neutral_species=d \
        detachment_controller:target=upper \
        "detachment_controller:upstream_position=mesh:length / 2" \
        detachment_controller:front_temperature=5 \
        detachment_controller:controller_gain=0.005 \
        detachment_controller:integral_time=0.1 \
        detachment_controller:control_offset=1 \
        detachment_controller:velocity_form=false \
        detachment_controller:diagnose=true \
        nout=300 timestep=1e6
    done
    ;;

  *)
    echo "Unknown step $step"
    exit 1
    ;;
  esac
done
