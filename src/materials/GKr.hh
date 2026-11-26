#pragma once

#include <G4Material.hh>
#include <G4MaterialPropertiesTable.hh>
#include <G4OpticalSurface.hh>
#include <G4SystemOfUnits.hh>

G4double GKr_Scintillation(G4double energy);
G4double GKr_refractive_index(G4double energy);
/// Rayleigh scattering length at `density_ratio` times the reference density.
G4double GKr_rayleigh_length(G4double energy, G4double density_ratio = 1);
/// `density_ratio`: gas density over the reference (273.15 K, 1 atm).
G4MaterialPropertiesTable* GKr_mpt(G4double density_ratio = 1);
/// Ideal-gas density of krypton.
G4double GKr_density(G4double pressure, G4double temperature);
G4Material* GKr_with_properties(G4double pressure    = 1 * CLHEP::atmosphere,
                                G4double temperature = 273.15 * CLHEP::kelvin);
G4OpticalSurface* GKr_surface();
