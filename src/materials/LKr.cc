#include "core/common.hh"
#include "core/utils.hh"
#include "materials/LKr.hh"

#include <G4SystemOfUnits.hh> // physical units such as `m` for metre

#include <n4-constants.hh>
#include <n4-material.hh>
#include <n4-sequences.hh>


G4double LKr_Scintillation(G4double energy) {
  // Argon, krypton, and xenon excimer luminescence: From the dilute gas to the condensed phase (E. Morikawa et al)
  // https://sci-hub.box/10.1063/1.457108
  G4double lambda_peak  = 146.7 * nm;
  G4double lambda_FWHM  =   9.0 * nm;
  G4double lambda_sigma = lambda_FWHM / 2.35;

  G4double E_peak  = c4::hc / lambda_peak;
  G4double E_sigma = E_peak * lambda_sigma / lambda_peak;
  return gaussian(energy, 1.0, E_peak, E_sigma);
}

G4double LKr_refractive_index(G4double energy) {
  // Expression not available in  https://refractiveindex.info/
  // Searched for the original source of Ar and Xe. Emily Grace has a thesis with this expressions and the one for Kr
  // https://pure.royalholloway.ac.uk/ws/portalfiles/portal/29369028/2018GraceEPHD.pdf (Section 3.6)
  auto wl_in_um = c4::hc / energy / um;
  auto n = std::sqrt( 1.4
                            + 0.2800 / (1.0 - std::pow(0.1236 / wl_in_um, 2))
                            + 0.0040 / (1.0 - std::pow(0.9653 / wl_in_um, 2)));
  if (n < 1) {
    std::printf("LKr refractive index < 1 for %f eV = %f nm\n", energy / eV, wl_in_um * 1e3);
    return 1.65;
  }

  return n;
}

G4MaterialPropertiesTable* LKr_mpt() {
  /// Scintillation yield from (Elena Aprile, Aleksey E. Bolotnikov, Alexander I. Bolozdynya and Tadayoshi Doke Noble Gas Detectors)
  /// Scintillation components from https://sci-hub.box/10.1063/1.457108     https://www.sciencedirect.com/science/article/pii/0029554X82906231?via%3Dihub

  // Sampling from ~110 nm to ~140 nm
  auto [sc_energies, sc_values] = n4::interpolate(LKr_Scintillation   , 500, c4::hc/(140*nm), c4::hc/(110*nm));
  auto [ri_energies, ri_values] = n4::interpolate(LKr_refractive_index, 200, OPTPHOT_MIN_E, OPTPHOT_MAX_E);

  return n4::material_properties()
    .add("RINDEX"                     , ri_energies, ri_values)
    .add("ABSLENGTH"                  , OPTPHOT_E_RANGE, {NO_ABSORPTION, NO_ABSORPTION})
    .add("RESOLUTIONSCALE"            ,     1        )
    .NEW("YIELDRATIO"                 ,     0.03     )
    .NEW("RAYLEIGH"                   ,    46   * cm )
    .NEW("ATTACHMENT"                 ,  1000   * ms )

    .add("SCINTILLATIONYIELD"         , 1 / (15.0 * eV))
    .add("SCINTILLATIONCOMPONENT1"    , sc_energies, sc_values ) // spectrum
    .add("SCINTILLATIONCOMPONENT2"    , sc_energies, sc_values ) // spectrum
    .add("SCINTILLATIONTIMECONSTANT1" , 2.0  * ns    )
    .add("SCINTILLATIONTIMECONSTANT2" , 85.0 * ns    )
    .add("SCINTILLATIONYIELD1"        , 0.33         )
    .add("SCINTILLATIONYIELD2"        , 0.67         )

    .done();
}

G4Material* LKr_with_properties() {
  auto opts = n4::material_options {.state = kStateLiquid};
  auto LKr  = n4::material_from_elements_N("n4_lKr", 2.418*g/cm3, opts, {{"Kr", 1}});
  LKr -> SetMaterialPropertiesTable(LKr_mpt());
  return LKr;
}

G4OpticalSurface *LKr_surface() {
  auto surface = new G4OpticalSurface("LKr surface", unified, ground, dielectric_dielectric, .01);
  surface -> SetMaterialPropertiesTable(LKr_mpt());
  return surface;
}