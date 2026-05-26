#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "canvas/Persistency/Common/FindManyP.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/ParameterSet.h"

#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/PFParticle.h"
#include "lardataobj/RecoBase/Shower.h"
#include "lardataobj/RecoBase/Slice.h"
#include "lardataobj/RecoBase/SpacePoint.h"
#include "lardataobj/RecoBase/Track.h"
#include "lardataobj/RecoBase/PFParticleMetadata.h"
#include "larsim/MCCheater/BackTrackerService.h"
#include "larsim/MCCheater/ParticleInventoryService.h"
#include "nusimdata/SimulationBase/MCParticle.h"
#include "nusimdata/SimulationBase/MCTruth.h"

#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace slicing {
  class SlicingNtuple;
}

class slicing::SlicingNtuple : public art::EDAnalyzer {
public:
  explicit SlicingNtuple(fhicl::ParameterSet const& p);
  void analyze(art::Event const& e) override;
  void beginJob() override;

private:
  struct MetaInfo {
    int hasMetadata = 0;
    int isClearCosmic = 0;
    int isBeamTarget = 0;
    float sliceIndex = -999.f;
    float beamCosmicScore = -999.f;
    float trackScore = -999.f;
    float nuScore = -999.f;
    float testBeamScore = -999.f;
    int nEntries = 0;
  };

  art::InputTag fSliceLabel;
  art::InputTag fPFParticleLabel;
  art::InputTag fTrackLabel;
  art::InputTag fShowerLabel;
  art::InputTag fSpacePointLabel;
  art::InputTag fMetadataLabel;
  float fMinBeamCosmicScore;

  TTree *fEventTree = nullptr;
  TTree *fSliceTree = nullptr;
  TTree *fPFPTree = nullptr;
  TTree *fHitTruthTree = nullptr;
  TTree *fMetadataTree = nullptr;
  TTree *fSpacePointTruthTree = nullptr;

  int run, subrun, event;

  int ev_nSlices, ev_nBeamSlices, ev_nPFP_total, ev_nHits_total;

  int sl_slice, sl_isBeamSlice, sl_nPFP_all, sl_nPFP_primary;
  int sl_nTracks, sl_nShowers, sl_nHits, sl_nHits_U, sl_nHits_V, sl_nHits_Z;
  float sl_targetScore;
  std::vector<int> sl_pfp_key, sl_pfp_self, sl_pfp_pdg, sl_pfp_isPrimary;
  std::vector<int> sl_pfp_isTrackLike, sl_pfp_isShowerLike, sl_pfp_nHits;
  std::vector<float> sl_pfp_beamCosmicScore;

  int pfp_slice, pfp_key, pfp_self, pfp_parent, pfp_isPrimary, pfp_pdg;
  int pfp_isTrackLike, pfp_isShowerLike, pfp_nHits, pfp_nDaughters;
  int pfp_hasMetadata, pfp_isClearCosmic, pfp_isBeamTarget;
  int pfp_nMetadataEntries;
  float pfp_sliceIndexMetadata, pfp_beamCosmicScore, pfp_trackScore;
  float pfp_nuScore, pfp_testBeamScore;

  int ht_slice, ht_pfp_key, ht_pfp_isPrimary, ht_hit_key;
  int ht_hit_plane, ht_hit_wire, ht_hit_tpc, ht_hit_cryo;
  float ht_hit_peakTime, ht_hit_integral, ht_hit_summedADC, ht_hit_peakAmp;
  int ht_true_trackID, ht_true_pdg, ht_true_origin, ht_true_primary_trackID;
  float ht_true_frac;
  int ht_true_ncontrib;

  int md_pfp_key, md_pfp_isPrimary, md_slice, md_nMetadataEntries;
  std::string md_key;
  float md_value;

  int sp_slice, sp_pfp_key, sp_key, sp_hit_key;
  float spx, spy, spz, sp_hit_integral, sp_hit_peakTime;
  int sp_true_pdg, sp_true_trackID, sp_true_primary_trackID;

  static float getMeta(std::map<std::string, float> const& props,
                       std::initializer_list<std::string> keys);
  MetaInfo readMeta(std::vector<art::Ptr<larpandoraobj::PFParticleMetadata>> const& metas) const;
  int inferTrackLike(int pdg, float trackScore, bool hasTrack, bool hasShower) const;
  int inferShowerLike(int pdg, float trackScore, bool hasTrack, bool hasShower) const;
  int getPrimaryTrackID(int trackID) const;
  void fillTruth(recob::Hit const& hit);
};

slicing::SlicingNtuple::SlicingNtuple(fhicl::ParameterSet const& p)
  : EDAnalyzer{p},
    fSliceLabel(p.get<art::InputTag>("SliceLabel")),
    fPFParticleLabel(p.get<art::InputTag>("PFParticleLabel")),
    fTrackLabel(p.get<art::InputTag>("TrackLabel")),
    fShowerLabel(p.get<art::InputTag>("ShowerLabel")),
    fSpacePointLabel(p.get<art::InputTag>("SpacePointLabel")),
    fMetadataLabel(p.get<art::InputTag>("MetadataLabel")),
    fMinBeamCosmicScore(p.get<float>("MinBeamCosmicScore", -0.225f))
{}

void slicing::SlicingNtuple::beginJob()
{
  art::ServiceHandle<art::TFileService> tfs;

  fEventTree = tfs->make<TTree>("eventTree", "one row per event");
  fEventTree->Branch("run", &run);
  fEventTree->Branch("subrun", &subrun);
  fEventTree->Branch("event", &event);
  fEventTree->Branch("nSlices", &ev_nSlices);
  fEventTree->Branch("nBeamSlices", &ev_nBeamSlices);
  fEventTree->Branch("nPFP_total", &ev_nPFP_total);
  fEventTree->Branch("nHits_total", &ev_nHits_total);

  fSliceTree = tfs->make<TTree>("sliceTree", "one row per Pandora slice");
  fSliceTree->Branch("run", &run);
  fSliceTree->Branch("subrun", &subrun);
  fSliceTree->Branch("event", &event);
  fSliceTree->Branch("slice", &sl_slice);
  fSliceTree->Branch("isBeamSlice", &sl_isBeamSlice);
  fSliceTree->Branch("slice_targetScore", &sl_targetScore);
  fSliceTree->Branch("nPFP_all", &sl_nPFP_all);
  fSliceTree->Branch("nPFP_primary", &sl_nPFP_primary);
  fSliceTree->Branch("nTracks", &sl_nTracks);
  fSliceTree->Branch("nShowers", &sl_nShowers);
  fSliceTree->Branch("nHits", &sl_nHits);
  fSliceTree->Branch("nHits_U", &sl_nHits_U);
  fSliceTree->Branch("nHits_V", &sl_nHits_V);
  fSliceTree->Branch("nHits_Z", &sl_nHits_Z);
  fSliceTree->Branch("pfp_key", &sl_pfp_key);
  fSliceTree->Branch("pfp_self", &sl_pfp_self);
  fSliceTree->Branch("pfp_pdg", &sl_pfp_pdg);
  fSliceTree->Branch("pfp_isPrimary", &sl_pfp_isPrimary);
  fSliceTree->Branch("pfp_isTrackLike", &sl_pfp_isTrackLike);
  fSliceTree->Branch("pfp_isShowerLike", &sl_pfp_isShowerLike);
  fSliceTree->Branch("pfp_beamCosmicScore", &sl_pfp_beamCosmicScore);
  fSliceTree->Branch("pfp_nHits", &sl_pfp_nHits);

  fPFPTree = tfs->make<TTree>("pfpTree", "one row per PFParticle");
  fPFPTree->Branch("run", &run);
  fPFPTree->Branch("subrun", &subrun);
  fPFPTree->Branch("event", &event);
  fPFPTree->Branch("slice", &pfp_slice);
  fPFPTree->Branch("pfp_key", &pfp_key);
  fPFPTree->Branch("pfp_self", &pfp_self);
  fPFPTree->Branch("pfp_parent", &pfp_parent);
  fPFPTree->Branch("pfp_isPrimary", &pfp_isPrimary);
  fPFPTree->Branch("pfp_pdg", &pfp_pdg);
  fPFPTree->Branch("pfp_isTrackLike", &pfp_isTrackLike);
  fPFPTree->Branch("pfp_isShowerLike", &pfp_isShowerLike);
  fPFPTree->Branch("pfp_hasMetadata", &pfp_hasMetadata);
  fPFPTree->Branch("pfp_isClearCosmic", &pfp_isClearCosmic);
  fPFPTree->Branch("pfp_isBeamTarget", &pfp_isBeamTarget);
  fPFPTree->Branch("pfp_sliceIndexMetadata", &pfp_sliceIndexMetadata);
  fPFPTree->Branch("pfp_beamCosmicScore", &pfp_beamCosmicScore);
  fPFPTree->Branch("pfp_trackScore", &pfp_trackScore);
  fPFPTree->Branch("pfp_nuScore", &pfp_nuScore);
  fPFPTree->Branch("pfp_testBeamScore", &pfp_testBeamScore);
  fPFPTree->Branch("pfp_nHits", &pfp_nHits);
  fPFPTree->Branch("pfp_nDaughters", &pfp_nDaughters);
  fPFPTree->Branch("pfp_nMetadataEntries", &pfp_nMetadataEntries);

  fHitTruthTree = tfs->make<TTree>("hitTruthTree", "one row per slice-associated hit");
  fHitTruthTree->Branch("run", &run);
  fHitTruthTree->Branch("subrun", &subrun);
  fHitTruthTree->Branch("event", &event);
  fHitTruthTree->Branch("slice", &ht_slice);
  fHitTruthTree->Branch("pfp_key", &ht_pfp_key);
  fHitTruthTree->Branch("pfp_isPrimary", &ht_pfp_isPrimary);
  fHitTruthTree->Branch("hit_key", &ht_hit_key);
  fHitTruthTree->Branch("hit_plane", &ht_hit_plane);
  fHitTruthTree->Branch("hit_wire", &ht_hit_wire);
  fHitTruthTree->Branch("hit_tpc", &ht_hit_tpc);
  fHitTruthTree->Branch("hit_cryo", &ht_hit_cryo);
  fHitTruthTree->Branch("hit_peakTime", &ht_hit_peakTime);
  fHitTruthTree->Branch("hit_integral", &ht_hit_integral);
  fHitTruthTree->Branch("hit_summedADC", &ht_hit_summedADC);
  fHitTruthTree->Branch("hit_peakAmp", &ht_hit_peakAmp);
  fHitTruthTree->Branch("true_trackID", &ht_true_trackID);
  fHitTruthTree->Branch("true_pdg", &ht_true_pdg);
  fHitTruthTree->Branch("true_origin", &ht_true_origin);
  fHitTruthTree->Branch("true_primary_trackID", &ht_true_primary_trackID);
  fHitTruthTree->Branch("true_frac", &ht_true_frac);
  fHitTruthTree->Branch("true_ncontrib", &ht_true_ncontrib);

  fMetadataTree = tfs->make<TTree>("metadataTree", "one row per PFParticle metadata key");
  fMetadataTree->Branch("run", &run);
  fMetadataTree->Branch("subrun", &subrun);
  fMetadataTree->Branch("event", &event);
  fMetadataTree->Branch("pfp_key", &md_pfp_key);
  fMetadataTree->Branch("pfp_isPrimary", &md_pfp_isPrimary);
  fMetadataTree->Branch("slice", &md_slice);
  fMetadataTree->Branch("nMetadataEntries", &md_nMetadataEntries);
  fMetadataTree->Branch("metadata_key", &md_key);
  fMetadataTree->Branch("metadata_value", &md_value);

  fSpacePointTruthTree = tfs->make<TTree>("spacePointTruthTree", "one row per PFParticle spacepoint-hit");
  fSpacePointTruthTree->Branch("run", &run);
  fSpacePointTruthTree->Branch("subrun", &subrun);
  fSpacePointTruthTree->Branch("event", &event);
  fSpacePointTruthTree->Branch("slice", &sp_slice);
  fSpacePointTruthTree->Branch("pfp_key", &sp_pfp_key);
  fSpacePointTruthTree->Branch("sp_key", &sp_key);
  fSpacePointTruthTree->Branch("spx", &spx);
  fSpacePointTruthTree->Branch("spy", &spy);
  fSpacePointTruthTree->Branch("spz", &spz);
  fSpacePointTruthTree->Branch("hit_key", &sp_hit_key);
  fSpacePointTruthTree->Branch("hit_integral", &sp_hit_integral);
  fSpacePointTruthTree->Branch("hit_peakTime", &sp_hit_peakTime);
  fSpacePointTruthTree->Branch("true_pdg", &sp_true_pdg);
  fSpacePointTruthTree->Branch("true_trackID", &sp_true_trackID);
  fSpacePointTruthTree->Branch("true_primary_trackID", &sp_true_primary_trackID);
}

float slicing::SlicingNtuple::getMeta(std::map<std::string, float> const& props,
                                      std::initializer_list<std::string> keys)
{
  for (auto const& key : keys) {
    auto it = props.find(key);
    if (it != props.end()) return it->second;
  }
  return -999.f;
}

slicing::SlicingNtuple::MetaInfo
slicing::SlicingNtuple::readMeta(std::vector<art::Ptr<larpandoraobj::PFParticleMetadata>> const& metas) const
{
  MetaInfo out;
  if (metas.empty()) return out;

  auto const& props = metas.front()->GetPropertiesMap();
  out.hasMetadata = 1;
  out.nEntries = props.size();
  out.isClearCosmic = getMeta(props, {"IsClearCosmic"}) > 0.5f;
  out.isBeamTarget = getMeta(props, {"IsBeamParticle", "IsTestBeam", "IsBeamTarget"}) > 0.5f;
  out.sliceIndex = getMeta(props, {"SliceIndex"});
  out.beamCosmicScore = getMeta(props, {"BeamCosmicScore", "BeamParticleIdScore"});
  out.trackScore = getMeta(props, {"TrackScore"});
  out.nuScore = getMeta(props, {"NuScore"});
  out.testBeamScore = getMeta(props, {"TestBeamScore"});
  return out;
}

int slicing::SlicingNtuple::inferTrackLike(int pdg, float trackScore, bool hasTrack, bool hasShower) const
{
  if (trackScore > -998.f) return trackScore > 0.5f;
  int apdg = std::abs(pdg);
  if (apdg == 13 || apdg == 211 || apdg == 321 || apdg == 2212) return 1;
  if (hasTrack && !hasShower) return 1;
  return 0;
}

int slicing::SlicingNtuple::inferShowerLike(int pdg, float trackScore, bool hasTrack, bool hasShower) const
{
  if (trackScore > -998.f) return trackScore <= 0.5f;
  int apdg = std::abs(pdg);
  if (apdg == 11 || apdg == 22) return 1;
  if (hasShower && !hasTrack) return 1;
  return 0;
}

int slicing::SlicingNtuple::getPrimaryTrackID(int trackID) const
{
  if (trackID == 0) return 0;

  art::ServiceHandle<cheat::ParticleInventoryService> pi;
  int current = std::abs(trackID);
  std::set<int> seen;

  while (current != 0 && seen.insert(current).second) {
    auto const* particle = pi->TrackIdToParticle_P(current);
    if (!particle) return current;

    int mother = std::abs(particle->Mother());
    if (mother == 0) return particle->TrackId();

    auto const* motherParticle = pi->TrackIdToParticle_P(mother);
    if (!motherParticle) return particle->TrackId();

    current = mother;
  }

  return current;
}

void slicing::SlicingNtuple::fillTruth(recob::Hit const& hit)
{
  ht_true_trackID = 0;
  ht_true_pdg = 0;
  ht_true_origin = 0;
  ht_true_primary_trackID = 0;
  ht_true_frac = 0.f;
  ht_true_ncontrib = 0;

  auto const clockData = art::ServiceHandle<detinfo::DetectorClocksService const>()->DataForJob();
  art::ServiceHandle<cheat::BackTrackerService> bt;
  art::ServiceHandle<cheat::ParticleInventoryService> pi;

  auto ides = bt->HitToTrackIDEs(clockData, hit);
  ht_true_ncontrib = ides.size();
  if (ides.empty()) return;

  double totalE = 0.0;
  double bestE = -1.0;
  int bestTrackID = 0;

  for (auto const& ide : ides) {
    totalE += ide.energy;
    if (ide.energy > bestE) {
      bestE = ide.energy;
      bestTrackID = ide.trackID;
    }
  }

  ht_true_trackID = bestTrackID;
  ht_true_frac = (totalE > 0.0) ? static_cast<float>(bestE / totalE) : 0.f;
  ht_true_primary_trackID = getPrimaryTrackID(bestTrackID);

  auto const* particle = pi->TrackIdToParticle_P(std::abs(bestTrackID));
  if (!particle) return;

  ht_true_pdg = particle->PdgCode();

  try {
    simb::MCTruth const& truth = pi->TrackIdToMCTruth(std::abs(bestTrackID));
    ht_true_origin = truth.Origin();
  }
  catch (...) {
    ht_true_origin = 0;
  }
}

void slicing::SlicingNtuple::analyze(art::Event const& e)
{
  run = e.id().run();
  subrun = e.id().subRun();
  event = e.id().event();

  auto sliceHandle = e.getHandle<std::vector<recob::Slice>>(fSliceLabel);
  auto pfpHandle = e.getHandle<std::vector<recob::PFParticle>>(fPFParticleLabel);
  auto spHandle = e.getHandle<std::vector<recob::SpacePoint>>(fSpacePointLabel);

  if (!sliceHandle.isValid()) return;

  std::unique_ptr<art::FindManyP<recob::PFParticle>> sliceToPFP;
  std::unique_ptr<art::FindManyP<recob::Hit>> sliceToHit;
  std::unique_ptr<art::FindManyP<recob::Track>> pfpToTrack;
  std::unique_ptr<art::FindManyP<recob::Shower>> pfpToShower;
  std::unique_ptr<art::FindManyP<recob::SpacePoint>> pfpToSP;
  std::unique_ptr<art::FindManyP<recob::Hit>> spToHit;
  std::unique_ptr<art::FindManyP<larpandoraobj::PFParticleMetadata>> pfpToMeta;

  try { sliceToPFP.reset(new art::FindManyP<recob::PFParticle>(sliceHandle, e, fPFParticleLabel)); } catch (...) {}
  try { sliceToHit.reset(new art::FindManyP<recob::Hit>(sliceHandle, e, fSliceLabel)); } catch (...) {}

  if (pfpHandle.isValid()) {
    try { pfpToTrack.reset(new art::FindManyP<recob::Track>(pfpHandle, e, fTrackLabel)); } catch (...) {}
    try { pfpToShower.reset(new art::FindManyP<recob::Shower>(pfpHandle, e, fShowerLabel)); } catch (...) {}
    try { pfpToSP.reset(new art::FindManyP<recob::SpacePoint>(pfpHandle, e, fSpacePointLabel)); } catch (...) {}
    try { pfpToMeta.reset(new art::FindManyP<larpandoraobj::PFParticleMetadata>(pfpHandle, e, fMetadataLabel)); } catch (...) {}
  }

  if (spHandle.isValid()) {
    try { spToHit.reset(new art::FindManyP<recob::Hit>(spHandle, e, fSpacePointLabel)); } catch (...) {}
  }

  std::unordered_map<size_t, int> pfpKeyToSlice;
  std::unordered_map<size_t, int> pfpKeyToNHits;
  std::unordered_map<size_t, std::pair<int, int>> hitKeyToPFP;

  ev_nSlices = sliceHandle->size();
  ev_nBeamSlices = 0;
  ev_nPFP_total = pfpHandle.isValid() ? pfpHandle->size() : 0;
  ev_nHits_total = 0;

  std::set<size_t> eventHitKeys;

  for (size_t is = 0; is < sliceHandle->size(); ++is) {
    auto pfps = sliceToPFP ? sliceToPFP->at(is) : std::vector<art::Ptr<recob::PFParticle>>{};
    for (auto const& pfp : pfps) pfpKeyToSlice[pfp.key()] = is;
  }

  if (pfpHandle.isValid() && pfpToSP && spToHit) {
    std::vector<art::Ptr<recob::PFParticle>> allPFPs;
    art::fill_ptr_vector(allPFPs, pfpHandle);

    for (auto const& pfp : allPFPs) {
      int nHits = 0;
      auto sps = pfpToSP->at(pfp.key());
      for (auto const& sp : sps) {
        auto hits = spToHit->at(sp.key());
        nHits += hits.size();
        for (auto const& hit : hits) {
          hitKeyToPFP[hit.key()] = {static_cast<int>(pfp.key()), pfp->IsPrimary() ? 1 : 0};
        }
      }
      pfpKeyToNHits[pfp.key()] = nHits;
    }
  }

  for (size_t is = 0; is < sliceHandle->size(); ++is) {
    sl_slice = is;
    sl_isBeamSlice = 0;
    sl_targetScore = -999.f;
    sl_nPFP_primary = 0;
    sl_nTracks = 0;
    sl_nShowers = 0;
    sl_nHits_U = sl_nHits_V = sl_nHits_Z = 0;

    sl_pfp_key.clear();
    sl_pfp_self.clear();
    sl_pfp_pdg.clear();
    sl_pfp_isPrimary.clear();
    sl_pfp_isTrackLike.clear();
    sl_pfp_isShowerLike.clear();
    sl_pfp_beamCosmicScore.clear();
    sl_pfp_nHits.clear();

    auto pfps = sliceToPFP ? sliceToPFP->at(is) : std::vector<art::Ptr<recob::PFParticle>>{};
    auto hits = sliceToHit ? sliceToHit->at(is) : std::vector<art::Ptr<recob::Hit>>{};

    sl_nPFP_all = pfps.size();
    sl_nHits = hits.size();

    for (auto const& hit : hits) {
      eventHitKeys.insert(hit.key());
      int plane = static_cast<int>(hit->View());
      if (plane == 0) ++sl_nHits_U;
      if (plane == 1) ++sl_nHits_V;
      if (plane == 2) ++sl_nHits_Z;

      ht_slice = is;
      ht_hit_key = hit.key();
      ht_hit_plane = plane;
      ht_hit_wire = hit->WireID().Wire;
      ht_hit_tpc = hit->WireID().TPC;
      ht_hit_cryo = hit->WireID().Cryostat;
      ht_hit_peakTime = hit->PeakTime();
      ht_hit_integral = hit->Integral();
      ht_hit_summedADC = hit->ROISummedADC();
      ht_hit_peakAmp = hit->PeakAmplitude();

      auto pfpMatch = hitKeyToPFP.find(hit.key());
      ht_pfp_key = (pfpMatch == hitKeyToPFP.end()) ? -1 : pfpMatch->second.first;
      ht_pfp_isPrimary = (pfpMatch == hitKeyToPFP.end()) ? 0 : pfpMatch->second.second;

      fillTruth(*hit);
      fHitTruthTree->Fill();
    }

    for (auto const& pfp : pfps) {
      auto metas = pfpToMeta ? pfpToMeta->at(pfp.key()) : std::vector<art::Ptr<larpandoraobj::PFParticleMetadata>>{};
      MetaInfo meta = readMeta(metas);

      bool hasTrack = pfpToTrack && !pfpToTrack->at(pfp.key()).empty();
      bool hasShower = pfpToShower && !pfpToShower->at(pfp.key()).empty();
      int isTrackLike = inferTrackLike(pfp->PdgCode(), meta.trackScore, hasTrack, hasShower);
      int isShowerLike = inferShowerLike(pfp->PdgCode(), meta.trackScore, hasTrack, hasShower);
      int nHits = pfpKeyToNHits.count(pfp.key()) ? pfpKeyToNHits[pfp.key()] : 0;

      if (pfp->IsPrimary()) ++sl_nPFP_primary;
      if (isTrackLike) ++sl_nTracks;
      if (isShowerLike) ++sl_nShowers;
      if (meta.beamCosmicScore > sl_targetScore) sl_targetScore = meta.beamCosmicScore;
      if (meta.isBeamTarget || meta.beamCosmicScore > fMinBeamCosmicScore) sl_isBeamSlice = 1;

      sl_pfp_key.push_back(pfp.key());
      sl_pfp_self.push_back(pfp->Self());
      sl_pfp_pdg.push_back(pfp->PdgCode());
      sl_pfp_isPrimary.push_back(pfp->IsPrimary() ? 1 : 0);
      sl_pfp_isTrackLike.push_back(isTrackLike);
      sl_pfp_isShowerLike.push_back(isShowerLike);
      sl_pfp_beamCosmicScore.push_back(meta.beamCosmicScore);
      sl_pfp_nHits.push_back(nHits);
    }

    if (sl_isBeamSlice) ++ev_nBeamSlices;
    fSliceTree->Fill();
  }

  if (pfpHandle.isValid()) {
    std::vector<art::Ptr<recob::PFParticle>> allPFPs;
    art::fill_ptr_vector(allPFPs, pfpHandle);

    for (auto const& pfp : allPFPs) {
      auto metas = pfpToMeta ? pfpToMeta->at(pfp.key()) : std::vector<art::Ptr<larpandoraobj::PFParticleMetadata>>{};
      MetaInfo meta = readMeta(metas);

      bool hasTrack = pfpToTrack && !pfpToTrack->at(pfp.key()).empty();
      bool hasShower = pfpToShower && !pfpToShower->at(pfp.key()).empty();

      pfp_key = pfp.key();
      pfp_slice = pfpKeyToSlice.count(pfp.key()) ? pfpKeyToSlice[pfp.key()] : -1;
      pfp_self = pfp->Self();
      pfp_parent = pfp->Parent();
      pfp_isPrimary = pfp->IsPrimary() ? 1 : 0;
      pfp_pdg = pfp->PdgCode();
      pfp_isTrackLike = inferTrackLike(pfp_pdg, meta.trackScore, hasTrack, hasShower);
      pfp_isShowerLike = inferShowerLike(pfp_pdg, meta.trackScore, hasTrack, hasShower);
      pfp_nHits = pfpKeyToNHits.count(pfp.key()) ? pfpKeyToNHits[pfp.key()] : 0;
      pfp_nDaughters = pfp->Daughters().size();

      pfp_hasMetadata = meta.hasMetadata;
      pfp_isClearCosmic = meta.isClearCosmic;
      pfp_isBeamTarget = meta.isBeamTarget;
      pfp_sliceIndexMetadata = meta.sliceIndex;
      pfp_beamCosmicScore = meta.beamCosmicScore;
      pfp_trackScore = meta.trackScore;
      pfp_nuScore = meta.nuScore;
      pfp_testBeamScore = meta.testBeamScore;
      pfp_nMetadataEntries = meta.nEntries;

      fPFPTree->Fill();

      for (auto const& metaPtr : metas) {
        auto const& props = metaPtr->GetPropertiesMap();
        for (auto const& kv : props) {
          md_pfp_key = pfp.key();
          md_pfp_isPrimary = pfp->IsPrimary() ? 1 : 0;
          md_slice = pfp_slice;
          md_nMetadataEntries = props.size();
          md_key = kv.first;
          md_value = kv.second;
          fMetadataTree->Fill();
        }
      }

      if (pfpToSP && spToHit) {
        auto sps = pfpToSP->at(pfp.key());
        for (auto const& sp : sps) {
          auto hits = spToHit->at(sp.key());
          auto xyz = sp->XYZ();

          for (auto const& hit : hits) {
            sp_slice = pfp_slice;
            sp_pfp_key = pfp.key();
            sp_key = sp.key();
            spx = xyz[0];
            spy = xyz[1];
            spz = xyz[2];
            sp_hit_key = hit.key();
            sp_hit_integral = hit->Integral();
            sp_hit_peakTime = hit->PeakTime();

            ht_true_trackID = ht_true_pdg = ht_true_primary_trackID = 0;
            fillTruth(*hit);
            sp_true_trackID = ht_true_trackID;
            sp_true_pdg = ht_true_pdg;
            sp_true_primary_trackID = ht_true_primary_trackID;

            fSpacePointTruthTree->Fill();
          }
        }
      }
    }
  }

  ev_nHits_total = eventHitKeys.size();
  fEventTree->Fill();
}

DEFINE_ART_MODULE(slicing::SlicingNtuple)

