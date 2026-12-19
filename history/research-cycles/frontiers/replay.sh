#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/molfrontier"
(cd ../.. && sha256sum --quiet -c research-cycles/frozen.sha256)
mkdir -p results
step() {
    echo "== $(date -u +%T) $PWD $*"
    python -u "$@"
}
series() {
    for f in "$@"; do step "$f.py"; done
}
case "${1:-all}" in
theory)
    cd theory
    series pair_support contacts total interval cover certify_cover enclose thermal independent stress polar alternatives parent_sign invariant_bound lower cotectic pathbound section section_heat last dry
    step cuts.py --n 1001 ;;
physics)
    cd physics
    series equal check_equal count_example integer temperature equal_uncertainty mixed_run heat_verify joint scarce interaction ;;
transfer)
    cd transfer
    step bridge_model.py test score
    series limits hold bridge_checks ;;
binary)
    cd binary
    series edge_contact count_law edge_screen link_law link_test nr_check caloric envelope band triple project apply compatible sensitivity shape check_shape terminal solute check_solute solute_open survey validate
    series higher check_higher ;;
solids)
    cd solids
    series lc revise support ceiling pixels joint probes flow check_flow window refine check_window isotherm ;;
forecast)
    cd forecast
    series local radius moments verify_moments sharpen unknown basinproof certify_basin basin_curve regular positive heats coupled jointproof certify_joint drops dropcontrast heatlaw triangles stable closure cyclecheck inl kf kf_reference emfsize check_emfsize emf terminal_emf
    series transport_heat absolute ceiling check_absolute thermal_chord pair four check_pair ratio ;;
extra)
    cd forecast
    series every check_every sparse opponents check_opponents design check_design complete_design check_complete assay assay_pairs check_assay ;;
final)
    cd forecast
    series controls across compatible_curve check_curve heat_stress check_stress ninth check_ninth ;;
plots)
    step figures.py ;;
check)
    cd forecast
    series certify_basin check_every check_opponents check_design check_complete check_assay check_curve check_stress check_ninth ;;
all)
    for d in theory physics transfer binary solids forecast extra final plots; do bash replay.sh "$d"; done ;;
*) echo "Unknown stage" >&2; exit 2 ;;
esac
