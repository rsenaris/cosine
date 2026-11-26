#include "G4ThreeVector.hh"
#include "core/config.hh"
#include "core/symbols.hh"
#include "generators/generic.hh"
#include "generators/position.hh"
#include "generators/scalar.hh"
#include "generators/selector.hh"

#include <n4-random.hh>

#include <G4VUserPrimaryGeneratorAction.hh>
#include <G4IonTable.hh>

#include <memory>


auto scint_energy(Medium m) {
  switch (m) {
    case Medium::XENON     : return 7.21 * eV;
    case Medium::KRYPTON   : return 8.27 * eV;
    case Medium::ARGON     : return 9.69 * eV;
    case Medium::ARGONXENON: return 7.21 * eV;
  }
}

std::unique_ptr<random_scalar> scint_gen(Medium m, f64 xe_fraction) {
  switch (m) {
    case Medium::XENON     : return std::make_unique<lxe_scintillation>();
//    case Medium::KRYPTON   : return ;
    case Medium::ARGON     : return std::make_unique<lar_scintillation>();
    case Medium::ARGONXENON: return std::make_unique<larxe_scintillation>(xe_fraction);
    default: break;
    }
  return nullptr;
}


std::unique_ptr<G4VUserPrimaryGeneratorAction> select_generator(const sim_config& s, const geometry_config& g) {
  auto isotropic = std::make_unique<n4::random::direction>();
  auto randompol = std::make_unique<n4::random::direction>();
  //auto sc_energy = scint_energy(g.medium);
  auto ene_generator = scint_gen(g.medium, g.xenon_fraction);
  G4VUserPrimaryGeneratorAction* gen{nullptr};

  switch (s.generator) {//We are calling the class attributte generator declared on config.hh

  case EventGenerator::DEBUG: {
    auto pos = std::make_unique<fixed_position_generator>(G4ThreeVector{0., 0., 1.});

    gen = (new generic_generator("geantino", s.nparticles))
      -> pos(std::move(pos))
      -> dir(std::make_unique<n4::random::direction>())
      -> pol(std::make_unique<n4::random::direction>())
      //    -> ene(std::make_unique<lxe_scintillation>())
      -> fix_ene(1 * eV)
    ;
    break;
  }

  case EventGenerator::S1: {
    //We adapt the position to the case of the cylinder
    //auto pos = std::make_unique<conical_volume_generator>(g.drift_length, g.el_r(), g.cath_r());
    auto pos = std::make_unique<cylindrical_volume_generator>(g.drift_length, 0, g.drift_r());
    //const G4ThreeVector pos = { 3 * g.drift_r() / 3, 0., g.drift_length / 2};
    //We don't need the z offset because the cylinder is already centered at 0
    pos -> offset_z( g.drift_length / 2);
    

    gen = (new generic_generator("opticalphoton", s.nparticles))
      -> pos(std::move(pos))
      //-> fix_pos(pos)
      -> dir(std::make_unique<n4::random::direction>())
      -> pol(std::make_unique<n4::random::direction>())
      -> ene(std::move(ene_generator))
  //    -> fix_ene(sc_energy)
    ;
    break;
  }

  case EventGenerator::S2: {
    auto pos = std::make_unique<el_generator>(g, 40 * um);
    //pos -> offset_z(-g.mesh_thick -g.d_gate_wire); // this is the position for the wires in pcolina
    pos -> offset_z(g.drift_length + g.frame_thick_mesh + g.d_gate_wire); //This is the position for the wires (where EL is generated for the cylinder)

    gen = (new generic_generator("opticalphoton", s.nparticles))
      -> pos(std::move(pos))
      -> dir(std::make_unique<n4::random::direction>())
      -> pol(std::make_unique<n4::random::direction>())
      -> ene(std::move(ene_generator))
      //-> fix_ene( sc_energy)
    ;
    break;
  }

  case EventGenerator::KR: {
    auto pos = std::make_unique<cylindrical_volume_generator>(g.drift_length, 0, g.drift_r());
    pos -> offset_z(g.drift_length / 2);

    gen = (new generic_generator(36, 83, 41.5575 * keV, 1))
      -> pos(std::move(pos))
      -> dir(std::make_unique<n4::random::direction>())
      -> pol(std::make_unique<n4::random::direction>())
      -> fix_ene(0 * eV)
    ;
    break;
  }

  case EventGenerator::FE: {
    auto gen_ = (new generic_generator(26, 55, 0.0, 1))
        -> dir(std::make_unique<n4::random::direction>())
        -> pol(std::make_unique<n4::random::direction>())
        -> fix_ene(0 * eV)
        ;
    if (s.vertex.has_value()) {
      auto pos = std::make_unique<fixed_position_generator>(s.vertex.value());
      pos -> offset_z(g.neck_length);
      gen = gen_ -> pos(std::move(pos));
    }
    else {
      auto offset = 0.1 * mm;
      auto pos = std::make_unique<cylindrical_volume_generator>(offset, 0.0, g.cath_r());
      pos -> offset_z(g.neck_length + g.drift_length - offset);

      gen = gen_ -> pos(std::move(pos));
    }
    break;
  }

  case EventGenerator::G0:{//Geantino generator
      auto pos = std::make_unique<cylindrical_volume_generator>(g.drift_length, 0, g.drift_r());//Declared in position.hh
      pos -> offset_z(g.drift_length / 2);
      
      gen = (new generic_generator("geantino", s.nparticles))
      -> pos(std::move(pos))
      //-> dir(std::make_unique<n4::random::direction>())
      // -> fix_dir({0, 0, 1}) //better to see only the mesh
      -> fix_dir({0, 0, -1}) // to the the cathode mesh
      //-> pol(std::make_unique<n4::random::direction>())
      -> fix_ene(41.5585 * keV)
      ;
      break;
  }

  case EventGenerator::CM: {
  // auto pos = std::make_unique<cylindrical_volume_generator>(g.drift_length, 0, g.drift_r());
  G4ThreeVector pos = {0., 0., 0.};

  gen = (new generic_generator(96, 244, 0.0, 1))
    -> fix_pos(pos)
    -> dir(std::make_unique<n4::random::direction>())
    -> pol(std::make_unique<n4::random::direction>())
    -> fix_ene(0.0 * eV)
  ;
  break;
  }

  case EventGenerator::CD: {
  // auto pos = std::make_unique<cylindrical_volume_generator>(g.drift_length, 0, g.drift_r());
  G4ThreeVector pos = {0., 0., 0.};

  gen = (new generic_generator(48, 109, 0.0, 1))
    -> fix_pos(pos)
    -> dir(std::make_unique<n4::random::direction>())
    -> pol(std::make_unique<n4::random::direction>())
    -> fix_ene(0.0 * eV)
  ;
  break;
  }
  }

  // Repeating the return type for the compiler, who was otherwise unsure
  return std::unique_ptr<G4VUserPrimaryGeneratorAction>{gen};
}
