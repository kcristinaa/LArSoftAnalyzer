simple_plugin(SlicingNtuple "module"

  # Geometry
  larcore::Geometry_Geometry_service
  larcorealg::Geometry

  # Data products
  lardataobj::RecoBase
  lardataobj::Simulation
  lardataobj::AnalysisBase
  
  # Truth information
  nusimdata::SimulationBase

  # DUNE utilities
  dunereco::AnaUtils

  # Detector services
  lardata::DetectorInfoServices_DetectorClocksServiceStandard_service

  # Backtracking / truth matching
  larsim::MCCheater_BackTrackerService_service
  larsim::MCCheater_ParticleInventoryService_service

  # ART framework
  art::Framework_Core
  art::Framework_Principal
  art::Framework_Services_Registry

  # ROOT output
  art_root_io::TFileService_service
  ROOT::Core
  ROOT::Tree

  # Core utilities
  canvas::canvas
  fhiclcpp::fhiclcpp
  cetlib::cetlib
  cetlib_except::cetlib_except
  messagefacility::MF_MessageLogger
)

install_headers()
install_source()
install_fhicl()

