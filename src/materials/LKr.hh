#pragma once

#include <G4Material.hh>
#include <G4MaterialPropertiesTable.hh>
#include <G4OpticalSurface.hh>

G4double LKr_Scintillation(G4double energy);
G4double LKr_refractive_index(G4double energy);

G4MaterialPropertiesTable* LKr_mpt();
G4Material*                LKr_with_properties();
G4OpticalSurface*          LKr_surface();