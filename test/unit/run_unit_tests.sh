#!/usr/bin/env bash
set -eu

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/../.." && pwd)"

# shellcheck source=/dev/null
. "$ROOT_DIR/test/scripts/test_runner.sh"

TEST_TIMEOUT="${FOX_TEST_TIMEOUT:-30s}"

run_test "unit::unit_cell_smoke" "$SCRIPT_DIR/unit_cell_smoke"
run_test "unit::crystallography_workflow" "$SCRIPT_DIR/crystallography_workflow"
run_test "unit::intrusive-ref" "$SCRIPT_DIR/api_intrusive_ref"

# --- api_spacegroup ---
run_test "unit::spacegroup" "$SCRIPT_DIR/api_spacegroup" "spacegroup"
run_test "unit::spacegroup-alternate-settings" "$SCRIPT_DIR/api_spacegroup" "spacegroup-alternate-settings"
run_test "unit::spacegroup-reflection-properties" "$SCRIPT_DIR/api_spacegroup" "spacegroup-reflection-properties"
run_test "unit::spacegroup-symmetry-operations" "$SCRIPT_DIR/api_spacegroup" "spacegroup-symmetry-operations"
run_test "unit::spacegroup-asymmetric-unit" "$SCRIPT_DIR/api_spacegroup" "spacegroup-asymmetric-unit"

# --- api_crystal ---
run_test "unit::scattering-power-atom" "$SCRIPT_DIR/api_crystal" "scattering-power-atom"
run_test "unit::crystal-atom" "$SCRIPT_DIR/api_crystal" "crystal-atom"
run_test "unit::crystal-scatterer-management" "$SCRIPT_DIR/api_crystal" "crystal-scatterer-management"
run_test "unit::unitcell-geometry" "$SCRIPT_DIR/api_crystal" "unitcell-geometry"
run_test "unit::crystal-retained-scatterer" "$SCRIPT_DIR/api_crystal" "crystal-retained-scatterer"
run_test "unit::crystal-connectatoms-retained" "$SCRIPT_DIR/api_crystal" "crystal-connectatoms-retained"
run_test "unit::crystal-connectatoms-legacy-flag" "$SCRIPT_DIR/api_crystal" "crystal-connectatoms-legacy-flag"
run_test "unit::crystal-xmlinput-retained" "$SCRIPT_DIR/api_crystal" "crystal-xmlinput-retained"
run_test "unit::crystal-context" "$SCRIPT_DIR/api_crystal" "crystal-context"
run_test "unit::crystal-parameter-teardown" "$SCRIPT_DIR/api_crystal" "crystal-parameter-teardown"
run_test "unit::zscatterer-retained" "$SCRIPT_DIR/api_crystal" "zscatterer-retained"

# --- api_molecule ---
run_test "unit::molecule-atoms-bonds" "$SCRIPT_DIR/api_molecule" "molecule-atoms-bonds"
run_test "unit::molecule-angles-dihedrals" "$SCRIPT_DIR/api_molecule" "molecule-angles-dihedrals"
run_test "unit::molecule-formula-loglikelihood" "$SCRIPT_DIR/api_molecule" "molecule-formula-loglikelihood"
run_test "unit::molecule-retained-children" "$SCRIPT_DIR/api_molecule" "molecule-retained-children"
run_test "unit::molecule-parent-expiry" "$SCRIPT_DIR/api_molecule" "molecule-parent-expiry"
run_test "unit::molecule-retained-power" "$SCRIPT_DIR/api_molecule" "molecule-retained-power"
run_test "unit::molecule-reload-retained" "$SCRIPT_DIR/api_molecule" "molecule-reload-retained"

# --- api_scattering ---
run_test "unit::singlecrystal-heap-radiation" "$SCRIPT_DIR/api_scattering" "singlecrystal-heap-radiation"
run_test "unit::radiation-parameter-lifetime" "$SCRIPT_DIR/api_scattering" "radiation-parameter-lifetime"
run_test "unit::scatteringdata-singlecrystal" "$SCRIPT_DIR/api_scattering" "scatteringdata-singlecrystal"
run_test "unit::scatteringdata-radiation-types" "$SCRIPT_DIR/api_scattering" "scatteringdata-radiation-types"
run_test "unit::diffractiondata-observed" "$SCRIPT_DIR/api_scattering" "diffractiondata-observed"
run_test "unit::singlecrystal-groundtruth-xray" "$SCRIPT_DIR/api_scattering" "singlecrystal-groundtruth-xray"
run_test "unit::singlecrystal-groundtruth-neutron" "$SCRIPT_DIR/api_scattering" "singlecrystal-groundtruth-neutron"
run_test "unit::singlecrystal-simulate-ungrouped" "$SCRIPT_DIR/api_scattering" "singlecrystal-simulate-ungrouped"
run_test "unit::singlecrystal-simulate-grouped-equal" "$SCRIPT_DIR/api_scattering" "singlecrystal-simulate-grouped-equal"
run_test "unit::singlecrystal-simulate-grouped-user" "$SCRIPT_DIR/api_scattering" "singlecrystal-simulate-grouped-user"

# --- api_cif ---
run_test "unit::cif-import" "$SCRIPT_DIR/api_cif" "cif-import"
run_test "unit::cif-data-fields" "$SCRIPT_DIR/api_cif" "cif-data-fields"
run_test "unit::cif-coordinate-conversion" "$SCRIPT_DIR/api_cif" "cif-coordinate-conversion"
run_test "unit::cif-truncated-values" "$SCRIPT_DIR/api_cif" "cif-truncated-values"

# --- api_refinableobj ---
run_test "unit::refinableobj-proxy-one-parent-prefix" "$SCRIPT_DIR/api_refinableobj" "proxy-one-parent-prefix"
run_test "unit::refinableobj-proxy-two-parent-prefix" "$SCRIPT_DIR/api_refinableobj" "proxy-two-parent-prefix"
run_test "unit::refinableobj-proxy-delegation" "$SCRIPT_DIR/api_refinableobj" "proxy-delegation"
run_test "unit::refinableobj-proxy-deep-hierarchy" "$SCRIPT_DIR/api_refinableobj" "proxy-deep-hierarchy"
run_test "unit::refinableobj-proxy-collision-fallback" "$SCRIPT_DIR/api_refinableobj" "proxy-collision-fallback"
run_test "unit::borrowed-parameter-lifetime" "$SCRIPT_DIR/api_refinableobj" "borrowed-parameter-lifetime"
run_test "unit::owned-parameter-lifetime" "$SCRIPT_DIR/api_refinableobj" "owned-parameter-lifetime"
run_test "unit::refinableobj-lsq-deriv-at-limit" "$SCRIPT_DIR/api_refinableobj" "lsq-deriv-at-limit"

# --- api_optimization ---
run_test "unit::heap-backed-compiled-lists" "$SCRIPT_DIR/api_optimization" "heap-backed-compiled-lists"
run_test "unit::refinablepar" "$SCRIPT_DIR/api_optimization" "refinablepar"
run_test "unit::refinableobj" "$SCRIPT_DIR/api_optimization" "refinableobj"
run_test "unit::optimizationobj" "$SCRIPT_DIR/api_optimization" "optimizationobj"
run_test "unit::optimizationobj-limits-options" "$SCRIPT_DIR/api_optimization" "optimizationobj-limits-options"
run_test "unit::lsqnumobj" "$SCRIPT_DIR/api_optimization" "lsqnumobj"
run_test "unit::lsqnumobj-residual-statistics" "$SCRIPT_DIR/api_optimization" "lsqnumobj-residual-statistics"
run_test "unit::lsqnumobj-threshold-magnitude" "$SCRIPT_DIR/api_optimization" "lsqnumobj-threshold-magnitude"
run_test "unit::lsqnumobj-preserve-original-parameter-names" "$SCRIPT_DIR/api_optimization" "lsqnumobj-preserve-original-parameter-names"
run_test "unit::lsqnumobj-starts-within-limits" "$SCRIPT_DIR/api_optimization" "lsqnumobj-starts-within-limits"
run_test "unit::lsqnumobj-fix-singular-middle-par" "$SCRIPT_DIR/api_optimization" "lsqnumobj-fix-singular-middle-par"
run_test "unit::lsqnumobj-fix-singular-par-one-left" "$SCRIPT_DIR/api_optimization" "lsqnumobj-fix-singular-par-one-left"

# --- api_indexing ---
run_test "unit::peaklist-simulate-volume" "$SCRIPT_DIR/api_indexing" "peaklist-simulate-volume"
run_test "unit::peaklist-add-remove" "$SCRIPT_DIR/api_indexing" "peaklist-add-remove"
run_test "unit::cellexplorer" "$SCRIPT_DIR/api_indexing" "cellexplorer"
run_test "unit::cellexplorer-configuration" "$SCRIPT_DIR/api_indexing" "cellexplorer-configuration"
run_test "unit::cellexplorer-dicvol-tetragonal" "$SCRIPT_DIR/api_indexing" "cellexplorer-dicvol-tetragonal"
run_test "unit::cellexplorer-dicvol-monoclinic" "$SCRIPT_DIR/api_indexing" "cellexplorer-dicvol-monoclinic"

# --- api_powderpattern ---
run_test "unit::heap-backed-radiation-textures" "$SCRIPT_DIR/api_powderpattern" "heap-backed-radiation-textures"
run_test "unit::powderpattern-background" "$SCRIPT_DIR/api_powderpattern" "powderpattern-background"
run_test "unit::background-parameter-lifetime" "$SCRIPT_DIR/api_powderpattern" "background-parameter-lifetime"
run_test "unit::powderpattern-background-hist" "$SCRIPT_DIR/api_powderpattern" "powderpattern-background-hist"
run_test "unit::powderpattern-background-hist-xml" "$SCRIPT_DIR/api_powderpattern" "powderpattern-background-hist-xml"
run_test "unit::powderpattern-obs-initialized" "$SCRIPT_DIR/api_powderpattern" "powderpattern-obs-initialized"
run_test "unit::powderpattern-diffraction" "$SCRIPT_DIR/api_powderpattern" "powderpattern-diffraction"
run_test "unit::powderpattern-scale-factor-lifetime" "$SCRIPT_DIR/api_powderpattern" "powderpattern-scale-factor-lifetime"
run_test "unit::powderpattern-component-ownership" "$SCRIPT_DIR/api_powderpattern" "powderpattern-component-ownership"
run_test "unit::powderpattern-component-copy" "$SCRIPT_DIR/api_powderpattern" "powderpattern-component-copy"
run_test "unit::powderpattern-component-xml-reload" "$SCRIPT_DIR/api_powderpattern" "powderpattern-component-xml-reload"
run_test "unit::powderpattern-fit-scale-begin-optimization" "$SCRIPT_DIR/api_powderpattern" "powderpattern-fit-scale-begin-optimization"
run_test "unit::powderpattern-diffraction-mur" "$SCRIPT_DIR/api_powderpattern" "powderpattern-diffraction-mur"
run_test "unit::powderpattern-linear-polar-rate" "$SCRIPT_DIR/api_powderpattern" "powderpattern-linear-polar-rate"
run_test "unit::powderpattern-texture-march-dollase" "$SCRIPT_DIR/api_powderpattern" "powderpattern-texture-march-dollase"
run_test "unit::texture-march-dollase-delete-phase" "$SCRIPT_DIR/api_powderpattern" "texture-march-dollase-delete-phase"
run_test "unit::powderpattern-release-hook" "$SCRIPT_DIR/api_powderpattern" "powderpattern-release-hook"
run_test "unit::powderpattern-diffraction-lebail-fhklobs" "$SCRIPT_DIR/api_powderpattern" "powderpattern-diffraction-lebail-fhklobs"
run_test "unit::powderpattern-diffraction-fhklobs-recalc" "$SCRIPT_DIR/api_powderpattern" "powderpattern-diffraction-fhklobs-recalc"
run_test "unit::powderpattern-diffraction-fhklobs-invalid" "$SCRIPT_DIR/api_powderpattern" "powderpattern-diffraction-fhklobs-invalid"
run_test "unit::powderpattern-diffraction-fhklobs-new-reflections" "$SCRIPT_DIR/api_powderpattern" "powderpattern-diffraction-fhklobs-new-reflections"
run_test "unit::powderpattern-diffraction-refl-profiles" "$SCRIPT_DIR/api_powderpattern" "powderpattern-diffraction-refl-profiles"
run_test "unit::powderpattern-diffraction-intensity-corr-max-stol" "$SCRIPT_DIR/api_powderpattern" "powderpattern-diffraction-intensity-corr-max-stol"
run_test "unit::powderpattern-import" "$SCRIPT_DIR/api_powderpattern" "powderpattern-import"
run_test "unit::scatteringcorr-subclasses" "$SCRIPT_DIR/api_powderpattern" "scatteringcorr-subclasses"
run_test "unit::reflectionprofile-pseudo-voigt" "$SCRIPT_DIR/api_powderpattern" "reflectionprofile-pseudo-voigt"
run_test "unit::reflectionprofile-pseudo-voigt-tch" "$SCRIPT_DIR/api_powderpattern" "reflectionprofile-pseudo-voigt-tch"
run_test "unit::reflectionprofile-double-exponential-pv" "$SCRIPT_DIR/api_powderpattern" "reflectionprofile-double-exponential-pv"
run_test "unit::powder-groundtruth-xray-pv-gaussian" "$SCRIPT_DIR/api_powderpattern" "powder-groundtruth-xray-pv-gaussian"
run_test "unit::powder-groundtruth-xray-pv-lorentzian" "$SCRIPT_DIR/api_powderpattern" "powder-groundtruth-xray-pv-lorentzian"
run_test "unit::reflectionprofile-pv-anisotropic-direct" "$SCRIPT_DIR/api_powderpattern" "reflectionprofile-pv-anisotropic-direct"
run_test "unit::powder-groundtruth-xray-anisotropic" "$SCRIPT_DIR/api_powderpattern" "powder-groundtruth-xray-anisotropic"
run_test "unit::powder-groundtruth-neutron-pv-gaussian" "$SCRIPT_DIR/api_powderpattern" "powder-groundtruth-neutron-pv-gaussian"
run_test "unit::powder-groundtruth-neutron-pv-lorentzian" "$SCRIPT_DIR/api_powderpattern" "powder-groundtruth-neutron-pv-lorentzian"
