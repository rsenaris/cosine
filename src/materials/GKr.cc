#include "core/common.hh"
#include "core/utils.hh"
#include "materials/GKr.hh"
#include "generators/scalar.hh"

#include <G4SystemOfUnits.hh>

#include <n4-constants.hh>
#include <n4-material.hh>
#include <n4-sequences.hh>

#include <algorithm>
#include <cmath>

// Reference conditions of the refractive-index formula and the density below.
const G4double GKR_REFERENCE_DENSITY     = 3.749e-3 * g/cm3;
const G4double GKR_REFERENCE_PRESSURE    = 1 * atmosphere;
const G4double GKR_REFERENCE_TEMPERATURE = 273.15 * kelvin;
// Number density at the reference conditions (Loschmidt constant).
const G4double GKR_REFERENCE_NUMBER_DENSITY = 2.6868e25 / m3;

// Wavelength window of the scintillation spectrum (peak +- ~4.7 sigma).
const G4double GKR_SCINT_LAMBDA_MIN = 125 * nm;
const G4double GKR_SCINT_LAMBDA_MAX = 165 * nm;

G4double GKr_Scintillation(G4double energy) {
  // Gaseous-krypton second continuum (Kr2* excimer) at 145 nm.
  // Reference: J. Phys. B 12 (1979), https://doi.org/10.1088/0022-3700/12/3/019

  constexpr G4double lambda_peak = 145.0 * nm;
  constexpr G4double lambda_FWHM = 10.0 * nm; // the paper says 11 at low pressure and 9 at high pressure
  auto lambda_sigma = lambda_FWHM / 2.35;
  auto E_peak = c4::hc / lambda_peak;
  auto E_sigma = E_peak * lambda_sigma / lambda_peak;
  return gaussian(energy, 1.0, E_peak, E_sigma);
}

G4double GKr_refractive_index(G4double energy) {
  // Bideau-Mehu et al., JQSRT 25 (1981) 395-402.
  // https://refractiveindex.info/?shelf=main&book=Kr&page=Bideau-Mehu
  // Gaseous krypton at T = 273.15 K and P = 1 atm.
  // Validated range: 140.4-623.4 nm, so the 145 nm peak is inside it.
  // The formula has poles at the Kr resonance lines (123.6 and 116.5 nm):
  // below 125 nm, where no Kr light is produced, it is held constant.

  if (energy <= 0.0) return 1.0;

  const G4double wl_in_um = std::max(c4::hc / energy, GKR_SCINT_LAMBDA_MIN) / um;
  const G4double inv_lambda2 = 1.0 / (wl_in_um * wl_in_um);

  const G4double n =
      1.0
      + 0.00253637 / (65.4742 - inv_lambda2)
      + 0.00273649 / (73.698  - inv_lambda2)
      + 0.0620802  / (181.08  - inv_lambda2);

  return n;
}

G4double GKr_rayleigh_length(G4double energy, G4double density_ratio) {
  // Rayleigh scattering of a dilute atomic gas:
  //   1/L = 32 pi^3 (n - 1)^2 / (3 lambda^4 N).
  // (n - 1) and N both scale with the density, so L scales as 1/density.
  // At the reference density: 35 m at 135 nm, 71 m at 145 nm, 142 m at 160 nm.
  const G4double lambda = std::max(c4::hc / energy, GKR_SCINT_LAMBDA_MIN);
  const G4double n_m1   = GKr_refractive_index(c4::hc / lambda) - 1;
  const G4double length = 3 * std::pow(lambda, 4) * GKR_REFERENCE_NUMBER_DENSITY
                        / (32 * std::pow(CLHEP::pi, 3) * n_m1 * n_m1);
  return length / density_ratio;
}


G4MaterialPropertiesTable* GKr_mpt(G4double density_ratio) {
  auto [sc_energies, sc_values] = n4::interpolate(GKr_Scintillation, 500,
                                                  c4::hc/GKR_SCINT_LAMBDA_MAX,
                                                  c4::hc/GKR_SCINT_LAMBDA_MIN);
  auto [ri_energies, ri_values] = n4::interpolate(GKr_refractive_index, 200, OPTPHOT_MIN_E, OPTPHOT_MAX_E);

  // GKr_refractive_index is for the reference density. In a dilute gas n - 1
  // and the Rayleigh scattering rate are proportional to the number density.
  for (auto& n : ri_values) n = 1 + (n - 1) * density_ratio;

  auto rayleigh = ri_energies;
  for (auto& e : rayleigh) e = GKr_rayleigh_length(e, density_ratio);

  return n4::material_properties()
    .add("RINDEX", ri_energies, ri_values)
    .add("ABSLENGTH", OPTPHOT_E_RANGE, {NO_ABSORPTION, NO_ABSORPTION})
    .add("RAYLEIGH", ri_energies, rayleigh)
    .add("RESOLUTIONSCALE", 1)
    .NEW("ATTACHMENT", 1000*ms)

    // W_sc = 80 eV +- 18 % (10 % stat (+) 15 % sys): preliminary Coimbra
    // values for 5.9-25 keV X-rays (75.3-82.9 eV), IBER 2023,
    // https://indico.global/event/8933/contributions/85434/attachments/39719/73910/IBER2023_krypton_primary_scint.pdf
    /// Scintillation yield from https://arxiv.org/pdf/physics/0511093 
    .add("SCINTILLATIONYIELD", 1/(61.2*eV))
    // Low-density excimer limits: 3.4 +- 0.1 ns fast and 270 +- 5 ns slow,
    // Morikawa et al. (1989). The fast/slow photon fractions are unknown, so
    // retain the slow-only yield until they are measured.
    .add("SCINTILLATIONCOMPONENT1", sc_energies, sc_values)
    .add("SCINTILLATIONCOMPONENT2", sc_energies, sc_values)
    .add("SCINTILLATIONTIMECONSTANT1", 270*ns)
    .add("SCINTILLATIONTIMECONSTANT2", 3.4*ns)
    .add("SCINTILLATIONYIELD1", 1.0)
    .add("SCINTILLATIONYIELD2", 0.0)
    .done();
}

G4double GKr_density(G4double pressure, G4double temperature) {
  // Ideal gas, scaled from the reference density at 273.15 K and 1 atm.
  // Krypton is less ideal than argon: at 10 bar and room temperature the real
  // density is ~2 % higher (second virial coefficient ~ -50 cm3/mol).
  return GKR_REFERENCE_DENSITY * (pressure / GKR_REFERENCE_PRESSURE)
                               * (GKR_REFERENCE_TEMPERATURE / temperature);
}

G4Material* GKr_with_properties(G4double pressure, G4double temperature) {
  auto density = GKr_density(pressure, temperature);
  auto opts    = n4::material_options {.state = kStateGas, .temp = temperature, .pressure = pressure};
  auto GKr     = n4::material_from_elements_N("n4_gKr", density, opts, {{"Kr", 1}});
  GKr->SetMaterialPropertiesTable(GKr_mpt(density / GKR_REFERENCE_DENSITY));
  return GKr;
}

G4OpticalSurface* GKr_surface() {
  auto surface = new G4OpticalSurface(
    "GKr surface", unified, ground, dielectric_dielectric, .01);
  surface->SetMaterialPropertiesTable(GKr_mpt());
  return surface;
}

// namespace {
// [[maybe_unused]] const bool registered = [] {
//   register_material("GKr",
//     [](const medium_conditions& c) { return GKr_with_properties(c.pressure, c.temperature); },
//     [](const medium_conditions&) {
//       return std::make_unique<sampled_spectrum>(GKr_Scintillation,
//                                                 c4::hc/GKR_SCINT_LAMBDA_MAX,
//                                                 c4::hc/GKR_SCINT_LAMBDA_MIN);
//     },
//     {"kryptongas"});
//   return true;
// }();
// }
