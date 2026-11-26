#include "core/common.hh"
#include "core/utils.hh"
#include "materials/GAr.hh"
#include "generators/scalar.hh"

#include <G4SystemOfUnits.hh>

#include <n4-constants.hh>
#include <n4-material.hh>
#include <n4-sequences.hh>

// Reference conditions of the refractive-index formula and the density below.
const G4double GAR_REFERENCE_DENSITY     = 1.784e-3 * g/cm3;
const G4double GAR_REFERENCE_PRESSURE    = 1 * atmosphere;
const G4double GAR_REFERENCE_TEMPERATURE = 273.15 * kelvin;

G4double GAr_Scintillation(G4double energy) {
  // Approximate gaseous-argon second continuum at 128 nm, FWHM 10 nm. 
  // Reference: https://10.1016/0167-5087(83)90028-5

  G4double lambda_peak = 128.0 * nm;
  G4double lambda_FWHM = 10.0 * nm;
  G4double lambda_sigma = lambda_FWHM / 2.35;

  G4double E_peak = c4::hc / lambda_peak;
  G4double E_sigma = E_peak * lambda_sigma / lambda_peak;
  
  return gaussian(energy, 1.0, E_peak, E_sigma);
}

G4double GAr_refractive_index(G4double energy) {
  // Bideau-Mehu et al., JQSRT 25 (1981) 395-402.
  // https://refractiveindex.info/?shelf=main&book=Ar&page=Bideau-Mehu
  // Gaseous argon at T = 273.15 K and P = 1 atm.
  // Validated range: 140.4–567.7 nm.
  // Extrapolated at 128 nm (second continuum).

  if (energy <= 0.0) return 1.0;

  const G4double wl_in_um = c4::hc / energy / um;
  const G4double inv_lambda2 = 1.0 / (wl_in_um * wl_in_um);

  const G4double n =
      1.0
      + 0.00250141  / (91.012 - inv_lambda2)
      + 0.000500283 / (87.892 - inv_lambda2)
      + 0.0522343   / (214.02 - inv_lambda2);

  return n;
}


G4MaterialPropertiesTable* GAr_mpt(G4double density_ratio) {
  /// Scintillation yield from https://arxiv.org/pdf/physics/0511093 
  /// Scintillation components from https://iopscience.iop.org/article/10.1088/1748-0221/3/02/P02001/pdf

  auto [sc_energies, sc_values] = n4::interpolate(GAr_Scintillation, 500, c4::hc/(140*nm), c4::hc/(110*nm));
  auto [ri_energies, ri_values] = n4::interpolate(GAr_refractive_index, 200, OPTPHOT_MIN_E, OPTPHOT_MAX_E);

  // GAr_refractive_index is for the reference density. In a dilute gas n - 1
  // and the Rayleigh scattering rate are proportional to the number density.
  for (auto& n : ri_values) n = 1 + (n - 1) * density_ratio;

  return n4::material_properties()
    .add("RINDEX", ri_energies, ri_values)
    .add("ABSLENGTH", OPTPHOT_E_RANGE, {NO_ABSORPTION, NO_ABSORPTION})
    .add("RESOLUTIONSCALE", 1)
    .NEW("YIELDRATIO", 0.03)
    .NEW("RAYLEIGH", 100*m / density_ratio)
    .NEW("ATTACHMENT", 1000*ms)

    .add("SCINTILLATIONYIELD", 1/(67.9*eV))
    .add("SCINTILLATIONCOMPONENT1", sc_energies, sc_values)
    .add("SCINTILLATIONCOMPONENT2", sc_energies, sc_values)
    .add("SCINTILLATIONTIMECONSTANT1", 11.3*ns)
    .add("SCINTILLATIONTIMECONSTANT2", 3.14*us)
    .add("SCINTILLATIONYIELD1", 0.15)
    .add("SCINTILLATIONYIELD2",  0.85)
    .done();    
}

G4double GAr_density(G4double pressure, G4double temperature) {
  // Ideal gas, scaled from the reference density at 273.15 K and 1 atm.
  // At 1-10 bar and room temperature argon departs from it by < 1 %.
  return GAR_REFERENCE_DENSITY * (pressure / GAR_REFERENCE_PRESSURE)
                               * (GAR_REFERENCE_TEMPERATURE / temperature);
}

G4Material* GAr_with_properties(G4double pressure, G4double temperature) {
  auto density = GAr_density(pressure, temperature);
  auto opts    = n4::material_options {.state = kStateGas, .temp = temperature, .pressure = pressure};
  auto GAr     = n4::material_from_elements_N("n4_gAr", density, opts, {{"Ar", 1}});
  GAr->SetMaterialPropertiesTable(GAr_mpt(density / GAR_REFERENCE_DENSITY));
  return GAr;
}

G4OpticalSurface* GAr_surface() {
  auto surface = new G4OpticalSurface(
    "GAr surface", unified, ground, dielectric_dielectric, .01);
  surface->SetMaterialPropertiesTable(GAr_mpt());
  return surface;
}

// namespace {
// [[maybe_unused]] const bool registered = [] {
//   register_material("GAr",
//     [](const medium_conditions& c) { return GAr_with_properties(c.pressure, c.temperature); },
//     [](const medium_conditions&) { return std::make_unique<gar_scintillation>(); },
//     {"argongas"});
//   return true;
// }();
// }