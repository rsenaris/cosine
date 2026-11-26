#pragma once

#include <G4Material.hh>
#include <G4MaterialPropertiesTable.hh>
#include <G4OpticalSurface.hh>
#include <G4SystemOfUnits.hh>

G4double GAr_Scintillation(G4double energy);
G4double GAr_refractive_index(G4double energy);
/// `density_ratio`: gas density over the reference (273.15 K, 1 atm).
G4MaterialPropertiesTable* GAr_mpt(G4double density_ratio = 1);
/// Ideal-gas density of argon.
G4double GAr_density(G4double pressure, G4double temperature);
G4Material* GAr_with_properties(G4double pressure    = 1 * CLHEP::atmosphere,
                                G4double temperature = 273.15 * CLHEP::kelvin);
G4OpticalSurface* GAr_surface();
