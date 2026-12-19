#pragma once

#include <array>

#include "correction.h"
#include "corrections.h"

namespace correction {
    class JetCorrectionProvider {
      public:
        enum class UncSource : int {
            Central = -1,
            JER = 0,
            Total = 1,
            RelativeBal = 2,
            HF = 3,
            BBEC1 = 4,
            EC2 = 5,
            Absolute = 6,
            FlavorQCD = 7,
            BBEC1_year = 8,
            Absolute_year = 9,
            EC2_year = 10,
            HF_year = 11,
            RelativeSample_year = 12
        };
        using ShiftedP4Map = std::map<std::pair<UncSource, UncScale>, RVecLV>;
        // JER smearing factor of each jet in each variation (1 where the jet is not smeared).
        using JerFactorMap = std::map<std::pair<UncSource, UncScale>, RVecF>;
        using ShiftedMassMap = std::map<std::pair<UncSource, UncScale>, RVecF>;

        // Soft-drop subjets and soft-drop mass of the AK8 jets in every variation (see getShiftedSubJets).
        struct SubJetShifts {
            ShiftedP4Map subjet_p4;
            ShiftedMassMap softdrop_mass;
        };

        // json_file_name - path to json file with corrections
        // e.g. /cvmfs/cms-griddata.cern.ch/cat/metadata/JME/2022_Summer2022/jet_jerc.json.gz

        // jecTag_corrName_algoType

        // jec_tag - a string describing when sample was produced and type of sample
        // e.g. Summer22_22Sep2023_V2_MC

        // algo - type of jet algorithm
        // e.g. AK4PFPuppi
        JetCorrectionProvider(std::string const& json_file_name,
                              std::string const& jetsmear_file_name,
                              std::string const& jec_tag,
                              std::string const& other_jec_tag,
                              std::string const& jer_tag,
                              std::string const& algo,
                              std::string const& fatjson_file_name,
                              std::string const& fatjec_tag,
                              std::string const& other_fatjec_tag,
                              std::string const& fatjer_tag,
                              std::string const& fatalgo,
                              std::string const& year,
                              bool is_data,
                              bool use_regrouped,
                              bool use_cmpd_jec)
            : corrset_(CorrectionSet::from_file(json_file_name)),
              jersmear_corr_(CorrectionSet::from_file(jetsmear_file_name)->at("JERSmear")),
              corr_jer_sf_(corrset_->at(jer_tag + "_ScaleFactor_" + algo)),
              corr_jer_sfUnc_(corrset_->at(jer_tag + "_SFUncertainty_" + algo)),
              corr_jer_res_(corrset_->at(jer_tag + "_PtResolution_" + algo)),
              cmpd_corr_(corrset_->compound().at(other_jec_tag + "_L1L2L3Res_" + algo)),
              corr_l1_(corrset_->at(other_jec_tag + "_L1FastJet_" + algo)),
              corr_l2_(corrset_->at(other_jec_tag + "_L2Relative_" + algo)),
              corr_l2l3res_(corrset_->at(other_jec_tag + "_L2L3Residual_" + algo)),
              fat_corrset_(CorrectionSet::from_file(fatjson_file_name)),
              fat_jersmear_corr_(CorrectionSet::from_file(jetsmear_file_name)->at("JERSmear")),
              fat_corr_jer_sf_(fat_corrset_->at(fatjer_tag + "_ScaleFactor_" + fatalgo)),
              fat_corr_jer_sfUnc_(fat_corrset_->at(fatjer_tag + "_SFUncertainty_" + fatalgo)),
              fat_corr_jer_res_(fat_corrset_->at(fatjer_tag + "_PtResolution_" + fatalgo)),
              fat_cmpd_corr_(fat_corrset_->compound().at(other_fatjec_tag + "_L1L2L3Res_" + fatalgo)),
              is_data_(is_data),
              year_(year),
              use_cmpd_jec_(use_cmpd_jec) {
            // map with uncertainty sources should only be filled for MC
            std::cout << "JetCorrectionProvider: init" << std::endl;
            // JEC levels of the AK4PFPuppi soft-drop subjets of the AK8 jets (see evaluateSubJetJEC): the levels that
            // MiniAOD applies to them, L2Relative x L3Absolute, and L2L3Residual on data.
            for (auto const& level : {"L2Relative", "L3Absolute", "L2L3Residual"}) {
                const std::string level_name(level);
                if (level_name == "L2L3Residual" && !is_data_)
                    continue;
                subjet_jec_levels_.emplace_back(corrset_->at(other_jec_tag + "_" + level_name + "_" + algo),
                                                level_name == "L2L3Residual");
            }
            if (!is_data_) {
                auto const& unc_map_ref = use_regrouped ? unc_map_regrouped : unc_map_total;
                for (auto const& [unc_source, unc_name] : unc_map_ref) {
                    std::string full_name = jec_tag;
                    full_name += '_';
                    full_name += unc_name;
                    full_name += '_';
                    if (year_dep_map.at(unc_source)) {
                        full_name += year;
                        full_name += '_';
                    }
                    std::string full_name_jet = full_name + algo;
                    std::string full_name_fat = full_name + fatalgo;
                    unc_map_[unc_source] = full_name_jet;
                    fat_unc_map_[unc_source] = full_name_fat;
                }
            }
        }

        float evaluateJECCompound(float pt_raw,
                                  float eta,
                                  float phi,
                                  float area,
                                  float rho,
                                  unsigned int run,
                                  bool require_run_number,
                                  bool wantPhi) const {
            float sf = 1.0;

            if (require_run_number) {
                if (wantPhi) {
                    sf = cmpd_corr_->evaluate({area, eta, pt_raw, rho, phi, (float)run});
                } else {
                    sf = cmpd_corr_->evaluate({area, eta, pt_raw, rho, (float)run});
                }
            } else {
                if (wantPhi) {
                    sf = cmpd_corr_->evaluate({area, eta, pt_raw, rho, phi});
                } else {
                    sf = cmpd_corr_->evaluate({area, eta, pt_raw, rho});
                }
            }

            return sf;
        }

        float evaluateJECSeparately(float pt_raw,
                                    float eta,
                                    float phi,
                                    float area,
                                    float rho,
                                    unsigned int run,
                                    bool require_run_number,
                                    bool wantPhi,
                                    bool isdata_,
                                    bool is2024Eta2To2p5) const {
            if (pt_raw <= 0.0)
                return 1.0;

            float pt_after = pt_raw;

            // 2) L1FastJet
            float c1 = corr_l1_->evaluate({area, eta, pt_after, rho});
            pt_after *= c1;

            // 3) L2Relative
            float c2 = 1.0;
            if (wantPhi) {
                c2 = corr_l2_->evaluate({eta, phi, pt_after});
            } else {
                c2 = corr_l2_->evaluate({eta, pt_after});
            }
            pt_after *= c2;

            // add L3 --> it's always 1

            // 4) Residual (solo data)
            // For MC-truth corrected pT < 30 GeV use L2L3Residual correction factor of MC-truth corrected pT = 30 GeV in 2.0 < |eta| < 2.5

            float cRes = 1.0;
            float pt_for_corr = pt_after;
            if (isdata_) {
                if (is2024Eta2To2p5 and pt_after < 30.) {
                    pt_for_corr = 30.;
                }
                if (require_run_number) {
                    cRes = corr_l2l3res_->evaluate({float(run), eta, pt_for_corr});
                } else {
                    cRes = corr_l2l3res_->evaluate({eta, pt_for_corr});
                }
            }

            pt_after *= cRes;

            return pt_after / pt_raw;
        }

        std::size_t findGenMatch(const double pt,
                                 const float eta,
                                 const float phi,
                                 const std::size_t genJetIdx,
                                 const ROOT::VecOps::RVec<float>& gen_pt,
                                 const ROOT::VecOps::RVec<float>& gen_eta,
                                 const ROOT::VecOps::RVec<float>& gen_phi,
                                 const double resolution,
                                 const bool isAK4 = true) const {
            const float m_genMatch_dR2max = isAK4 ? 0.2 * 0.2 : 0.4 * 0.4;  // half cone squared
            const float m_genMatch_dPtmax = 3;                              // 3 times the resolution
            auto get_dr2 = [](float phi, float eta, float gen_phi, float gen_eta) -> float {
                const auto dphi = ROOT::Math::VectorUtil::Phi_mpi_pi(gen_phi - phi);
                const auto deta = gen_eta - eta;
                return dphi * dphi + deta * deta;
            };
            auto check_resolution = [resolution, m_genMatch_dPtmax](float pt, float gen_pt) -> bool {
                return std::abs(gen_pt - pt) < m_genMatch_dPtmax * resolution;
            };

            // First check if matched genJet from NanoAOD is acceptable
            if (genJetIdx < gen_pt.size()) {
                const float dr2 = get_dr2(phi, eta, gen_phi[genJetIdx], gen_eta[genJetIdx]);
                if ((dr2 < m_genMatch_dR2max) && check_resolution(pt, gen_pt[genJetIdx])) {
                    return genJetIdx;
                }
            }

            std::size_t igBest{gen_pt.size()};
            auto dr2Min = std::numeric_limits<float>::max();
            for (std::size_t ig{0}; ig != gen_pt.size(); ++ig) {
                const auto dr2 = get_dr2(phi, eta, gen_phi[ig], gen_eta[ig]);
                if ((dr2 < dr2Min) && (dr2 < m_genMatch_dR2max)) {
                    if (check_resolution(pt, gen_pt[ig])) {
                        dr2Min = dr2;
                        igBest = ig;
                    }
                }
            }
            return igBest;
        }

        std::map<std::pair<UncSource, UncScale>, RVecLV> getShiftedP4_Base(const RVecF& pt_vec,
                                                                           const RVecF& eta_vec,
                                                                           const RVecF& phi_vec,
                                                                           const RVecF& mass_vec,
                                                                           const RVecF& rawFactor_vec,
                                                                           const RVecF& area_vec,
                                                                           const float rho,
                                                                           int64_t event,
                                                                           bool apply_jer,
                                                                           bool reapply_jec,
                                                                           bool require_run_number,
                                                                           const unsigned int run,
                                                                           bool wantPhi,
                                                                           bool apply_forward_jet_horns_fix,
                                                                           std::map<UncSource, std::string> unc_map,
                                                                           const std::unique_ptr<CorrectionSet>& corrset,
                                                                           const Correction::Ref& corr_jer_sf,
                                                                           const Correction::Ref& corr_jer_sfUnc,
                                                                           const Correction::Ref& jersmear_corr,
                                                                           const Correction::Ref& corr_jer_res,
                                                                           const bool isAK4,
                                                                           const RVecF& gen_pt_vec = {},
                                                                           const RVecF& gen_eta_vec = {},
                                                                           const RVecF& gen_phi_vec = {},
                                                                           const RVecI& genJetIdx_vec = {},
                                                                           JerFactorMap* jer_factors = nullptr) const {
            std::map<std::pair<UncSource, UncScale>, RVecLV> all_shifted_p4;
            const size_t sz = pt_vec.size();
            // The gen match reads all three gen-jet vectors and the NanoAOD index of every jet.
            if (!gen_pt_vec.empty() && (gen_eta_vec.size() != gen_pt_vec.size() ||
                                        gen_phi_vec.size() != gen_pt_vec.size() || genJetIdx_vec.size() != sz))
                throw std::runtime_error("JetCorrectionProvider: inconsistent gen-jet inputs for the JER match");

            // ============================================================
            // Build list of variations
            // ============================================================

            std::vector<std::pair<UncSource, UncScale>> variations;
            variations.emplace_back(UncSource::Central, UncScale::Central);

            if (!is_data_) {
                for (const auto& unc_scale : {UncScale::Up, UncScale::Down}) {
                    for (const auto& [unc_source, unc_name] : unc_map) {
                        variations.emplace_back(unc_source, unc_scale);
                    }
                }
            }

            // ============================================================
            // Main loop over uncertainties
            // ============================================================

            for (const auto& [unc_source, unc_scale] : variations) {
                RVecLV shifted_p4(sz);
                RVecF jer_factor(sz, 1.f);
                for (size_t i = 0; i < sz; ++i) {
                    const float eta = eta_vec[i];
                    const float phi = phi_vec[i];
                    const float abs_eta = std::abs(eta);

                    // ====================================================
                    // Start from NanoAOD values
                    // ====================================================

                    float corrected_pt = pt_vec[i];
                    float corrected_mass = mass_vec[i];

                    // ====================================================
                    // Reapply JEC
                    // ====================================================

                    if (reapply_jec) {
                        const float raw_sf = 1.f - rawFactor_vec[i];
                        const float pt_raw = pt_vec[i] * raw_sf;
                        const float mass_raw = mass_vec[i] * raw_sf;

                        const bool is2024Eta2To2p5 = (year_ == "2024" && abs_eta > 2.f && abs_eta < 2.5f);

                        float jec_sf = 1.f;

                        if (use_cmpd_jec_ && !is2024Eta2To2p5) {
                            jec_sf = evaluateJECCompound(
                                pt_raw, eta, phi, area_vec[i], rho, run, require_run_number, wantPhi);
                        } else {
                            jec_sf = evaluateJECSeparately(pt_raw,
                                                           eta,
                                                           phi,
                                                           area_vec[i],
                                                           rho,
                                                           run,
                                                           require_run_number,
                                                           wantPhi,
                                                           is_data_,
                                                           is2024Eta2To2p5);
                        }

                        corrected_pt = pt_raw * jec_sf;
                        corrected_mass = mass_raw * jec_sf;
                    }

                    // ====================================================
                    // JER smearing
                    // ====================================================

                    float jersmear_factor = 1.f;

                    if (apply_jer && !is_data_) {
                        // ------------------------------------------------
                        // pt resolution
                        // ------------------------------------------------

                        const float jer_pt_res = corr_jer_res->evaluate({eta, corrected_pt, rho});

                        // ------------------------------------------------
                        // Find valid gen match
                        // Same logic as JetMETVariationsCalculatorBase
                        // ------------------------------------------------

                        float genjet_pt = -1.f;

                        if (!gen_pt_vec.empty()) {
                            const size_t genJetIdx_nano_size = genJetIdx_vec.size();
                            const size_t gen_pt_size = gen_pt_vec.size();
                            const size_t gen_size = (i < genJetIdx_nano_size && genJetIdx_vec[i] >= 0)
                                                        ? static_cast<size_t>(genJetIdx_vec[i])
                                                        : gen_pt_size;
                            const auto matched_idx = findGenMatch(corrected_pt,
                                                                  eta,
                                                                  phi,
                                                                  gen_size,
                                                                  gen_pt_vec,
                                                                  gen_eta_vec,
                                                                  gen_phi_vec,
                                                                  jer_pt_res * corrected_pt,
                                                                  isAK4);

                            if (matched_idx < gen_pt_vec.size()) {
                                genjet_pt = gen_pt_vec[matched_idx];
                            }
                        }

                        // ------------------------------------------------
                        // JER scale factor
                        // ------------------------------------------------

                        float jer_sf = corr_jer_sf->evaluate({eta, corrected_pt});
                        const float jer_sf_unc = corr_jer_sfUnc->evaluate({eta, corrected_pt});

                        // ------------------------------------------------
                        // JER scale factor tag
                        // ------------------------------------------------

                        std::string jer_tag = "nom";

                        if (unc_source == UncSource::JER) {
                            if (unc_scale == UncScale::Up) {
                                jer_tag = "up";
                                jer_sf = jer_sf * (1 + jer_sf_unc);
                            } else if (unc_scale == UncScale::Down) {
                                jer_tag = "down";
                                jer_sf = jer_sf * (1 - jer_sf_unc);
                            }
                        }

                        // ------------------------------------------------
                        // JER smearing
                        // ------------------------------------------------

                        jersmear_factor = jersmear_corr->evaluate(
                            {corrected_pt, eta, genjet_pt, rho, static_cast<CorrectionInt>(event), jer_pt_res, jer_sf});

                        // If jersmear factor is negative, it should be reset to 1
                        // https://cms-jerc.web.cern.ch/JER/#smearing-procedures
                        // Proof in python format that the negative safety is NOT implemented internally
                        // >>> import correctionlib
                        // >>> corrset = correctionlib.CorrectionSet.from_file("/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/JER-Smearing/latest/jer_smear.json.gz")
                        // >>> c = corrset['JERSmear']
                        // >>> c.evaluate(pt, eta, genjet, rho, 136883, jer, jersf)
                        // -1.0618014379136045
                        // >>> pt
                        // 106.42100524902344
                        // >>> eta
                        // 1.5625
                        // >>> genjet
                        // -1.0
                        // >>> rho
                        // 62.69664764404297
                        // >>> jer
                        // 1.0
                        // >>> jersf
                        // 1.2209999561309814

                        if (jersmear_factor < 0.0) {
                            jersmear_factor = 1.f;
                        }

                        // ------------------------------------------------
                        // Forward jet horn fix
                        // ------------------------------------------------

                        const bool is_fatjet_in_horn = (abs_eta >= 2.5f && abs_eta <= 3.f);
                        const bool has_gen_match = (genjet_pt > 0.f);

                        if (apply_forward_jet_horns_fix && is_fatjet_in_horn && !has_gen_match) {
                            jersmear_factor = 1.f;
                        }

                        corrected_pt *= jersmear_factor;
                        corrected_mass *= jersmear_factor;
                    }
                    jer_factor[i] = jersmear_factor;

                    // ====================================================
                    // JES uncertainties
                    // ====================================================

                    if (unc_source != UncSource::Central && unc_source != UncSource::JER) {
                        const auto corr = corrset->at(unc_map.at(unc_source));

                        const float unc = corr->evaluate({eta, corrected_pt});

                        const float sf = 1.f + static_cast<int>(unc_scale) * unc;

                        corrected_pt *= sf;
                        corrected_mass *= sf;
                    }

                    // ====================================================
                    // Build Lorentz vector
                    // ====================================================

                    shifted_p4[i] = LorentzVectorM(corrected_pt, eta, phi, corrected_mass);
                }

                all_shifted_p4.insert({{unc_source, unc_scale}, shifted_p4});
                if (jer_factors)
                    jer_factors->insert({{unc_source, unc_scale}, jer_factor});
            }

            return all_shifted_p4;
        }

        std::map<std::pair<UncSource, UncScale>, RVecLV> getShiftedP4_Jet(const RVecF& Jet_pt,
                                                                          const RVecF& Jet_eta,
                                                                          const RVecF& Jet_phi,
                                                                          const RVecF& Jet_mass,
                                                                          const RVecF& Jet_rawFactor,
                                                                          const RVecF& Jet_area,
                                                                          const float rho,
                                                                          int64_t event,
                                                                          bool apply_jer,
                                                                          bool reapply_jec,
                                                                          bool require_run_number,
                                                                          const unsigned int run,
                                                                          bool wantPhi,
                                                                          bool apply_forward_jet_horns_fix,
                                                                          const RVecF& GenJet_pt = {},
                                                                          const RVecF& GenJet_eta = {},
                                                                          const RVecF& GenJet_phi = {},
                                                                          const RVecI& Jet_genJetIdx = {}) const {
            return getShiftedP4_Base(Jet_pt,
                                     Jet_eta,
                                     Jet_phi,
                                     Jet_mass,
                                     Jet_rawFactor,
                                     Jet_area,
                                     rho,
                                     event,
                                     apply_jer,
                                     reapply_jec,
                                     require_run_number,
                                     run,
                                     wantPhi,
                                     apply_forward_jet_horns_fix,
                                     unc_map_,
                                     corrset_,
                                     corr_jer_sf_,
                                     corr_jer_sfUnc_,
                                     jersmear_corr_,
                                     corr_jer_res_,
                                     true,
                                     GenJet_pt,
                                     GenJet_eta,
                                     GenJet_phi,
                                     Jet_genJetIdx);
        }

        std::map<std::pair<UncSource, UncScale>, RVecLV> getShiftedP4_FatJet(const RVecF& FatJet_pt,
                                                                             const RVecF& FatJet_eta,
                                                                             const RVecF& FatJet_phi,
                                                                             const RVecF& FatJet_mass,
                                                                             const RVecF& FatJet_rawFactor,
                                                                             const RVecF& FatJet_area,
                                                                             const float rho,
                                                                             int64_t event,
                                                                             bool apply_jer,
                                                                             bool reapply_jec,
                                                                             bool require_run_number,
                                                                             const unsigned int run,
                                                                             bool wantPhi,
                                                                             bool apply_forward_jet_horns_fix,
                                                                             const RVecF& GenFatJet_pt = {},
                                                                             const RVecF& GenFatJet_eta = {},
                                                                             const RVecF& GenFatJet_phi = {},
                                                                             const RVecI& FatJet_genJetIdx = {}) const {
            return getShiftedP4_Base(FatJet_pt,
                                     FatJet_eta,
                                     FatJet_phi,
                                     FatJet_mass,
                                     FatJet_rawFactor,
                                     FatJet_area,
                                     rho,
                                     event,
                                     apply_jer,
                                     reapply_jec,
                                     require_run_number,
                                     run,
                                     wantPhi,
                                     apply_forward_jet_horns_fix,
                                     fat_unc_map_,
                                     fat_corrset_,
                                     fat_corr_jer_sf_,
                                     fat_corr_jer_sfUnc_,
                                     fat_jersmear_corr_,
                                     fat_corr_jer_res_,
                                     false,
                                     GenFatJet_pt,
                                     GenFatJet_eta,
                                     GenFatJet_phi,
                                     FatJet_genJetIdx);
        }

        // JEC factor of one AK4PFPuppi soft-drop subjet: L2Relative x L3Absolute (x L2L3Residual on data), the levels
        // that MiniAOD applies to the subjets. Inputs are matched by name, so the era differences (JetPhi in 2023BPix
        // and later, run in the data residual) need no flags. As for the AK4 jets (evaluateJECSeparately), the 2024
        // data residual of a subjet with 2 < |eta| < 2.5 and pt < 30 GeV is taken at pt = 30 GeV.
        float evaluateSubJetJEC(float pt_raw, float eta, float phi, unsigned int run) const {
            if (pt_raw <= 0.f)
                return 1.f;
            const bool is2024Eta2To2p5 = year_ == "2024" && std::abs(eta) > 2.f && std::abs(eta) < 2.5f;
            double pt = pt_raw;
            for (auto const& [corr, is_residual] : subjet_jec_levels_) {
                const double pt_input = (is_residual && is2024Eta2To2p5 && pt < 30.) ? 30. : pt;
                std::vector<Variable::Type> inputs;
                for (auto const& var : corr->inputs()) {
                    const std::string& name = var.name();
                    double value;
                    if (name == "JetPt")
                        value = pt_input;
                    else if (name == "JetEta")
                        value = eta;
                    else if (name == "JetPhi")
                        value = phi;
                    else if (name == "run")
                        value = run;
                    else
                        throw std::runtime_error("JetCorrectionProvider: unexpected input " + name + " of " +
                                                 corr->name());
                    if (var.type() == Variable::VarType::integer)
                        inputs.emplace_back(static_cast<CorrectionInt>(value));
                    else
                        inputs.emplace_back(value);
                }
                pt *= corr->evaluate(inputs);
            }
            return static_cast<float>(pt / pt_raw);
        }

        // Soft-drop subjets and soft-drop mass of the AK8 jets in every variation of getShiftedP4_FatJet.
        // NanoAOD FatJet_msoftdrop is groomedMass("SoftDropPuppi"): the mass of the sum of the soft-drop subjets, as
        // corrected at the MiniAOD step (AK4PFPuppi L2Relative x L3Absolute, x L2L3Residual on data). NanoAOD copies
        // the subjets unchanged and re-corrects only the AK8 jet. If that JEC differs from the current one (2023 data
        // NanoAODv12: subjet JEC 1.00-1.03 vs 1.11-1.17 now), the stored soft-drop mass is biased. Here, in every
        // variation:
        //  - each subjet is uncorrected with SubJet_rawFactor and corrected again with evaluateSubJetJEC;
        //  - in MC it takes the JER smearing factor of its AK8 jet (the nearest in dR if two AK8 jets list it), and
        //    the JES uncertainty sources of the AK4 jets at its own eta and pt;
        //  - the soft-drop mass is the mass of the sum of the subjets, as in NanoAOD. An AK8 jet with one subjet
        //    takes its mass, an AK8 jet without subjets keeps the NanoAOD value (-1). A subjet with pt <= 0 is a
        //    null vector, so it adds nothing. Any other subjet index pair cannot come from NanoAOD and throws.
        // The AK8 jets are shifted as in getShiftedP4_FatJet, which is called again here for their JER factors.
        template <typename IdxVec>
        SubJetShifts getShiftedSubJets(const RVecF& FatJet_pt,
                                       const RVecF& FatJet_eta,
                                       const RVecF& FatJet_phi,
                                       const RVecF& FatJet_mass,
                                       const RVecF& FatJet_rawFactor,
                                       const RVecF& FatJet_area,
                                       const RVecF& FatJet_msoftdrop,
                                       const IdxVec& FatJet_subJetIdx1,
                                       const IdxVec& FatJet_subJetIdx2,
                                       const RVecF& SubJet_pt,
                                       const RVecF& SubJet_eta,
                                       const RVecF& SubJet_phi,
                                       const RVecF& SubJet_mass,
                                       const RVecF& SubJet_rawFactor,
                                       const float rho,
                                       int64_t event,
                                       bool apply_jer,
                                       bool reapply_jec,
                                       bool require_run_number,
                                       const unsigned int run,
                                       bool wantPhi,
                                       bool apply_forward_jet_horns_fix,
                                       const RVecF& GenFatJet_pt = {},
                                       const RVecF& GenFatJet_eta = {},
                                       const RVecF& GenFatJet_phi = {},
                                       const RVecI& FatJet_genJetIdx = {}) const {
            JerFactorMap jer_factors;
            getShiftedP4_Base(FatJet_pt,
                              FatJet_eta,
                              FatJet_phi,
                              FatJet_mass,
                              FatJet_rawFactor,
                              FatJet_area,
                              rho,
                              event,
                              apply_jer,
                              reapply_jec,
                              require_run_number,
                              run,
                              wantPhi,
                              apply_forward_jet_horns_fix,
                              fat_unc_map_,
                              fat_corrset_,
                              fat_corr_jer_sf_,
                              fat_corr_jer_sfUnc_,
                              fat_jersmear_corr_,
                              fat_corr_jer_res_,
                              false,
                              GenFatJet_pt,
                              GenFatJet_eta,
                              GenFatJet_phi,
                              FatJet_genJetIdx,
                              &jer_factors);

            const size_t n_fat = FatJet_pt.size();
            const int n_sub = SubJet_pt.size();
            auto is_valid = [n_sub](int idx) { return idx >= 0 && idx < n_sub; };

            // Subjet indices of each AK8 jet: (-1, -1) for none, (i, -1) for one; anything else is not NanoAOD.
            std::vector<std::array<int, 2>> fat_subjets(n_fat);
            for (size_t i = 0; i < n_fat; ++i) {
                const int idx1 = FatJet_subJetIdx1[i];
                const int idx2 = FatJet_subJetIdx2[i];
                const bool ok = (idx1 == -1 && idx2 == -1) || (is_valid(idx1) && (idx2 == -1 || is_valid(idx2)));
                if (!ok)
                    throw std::runtime_error("JetCorrectionProvider: invalid subjet indices (" + std::to_string(idx1) +
                                             ", " + std::to_string(idx2) + ") of AK8 jet " + std::to_string(i) +
                                             " with " + std::to_string(n_sub) + " subjets");
                fat_subjets[i] = {idx1, idx2};
            }

            // AK8 jet of each subjet, for its JER smearing factor: the nearest in dR if two AK8 jets list it.
            std::vector<int> parent(n_sub, -1);
            std::vector<double> parent_dr2(n_sub, std::numeric_limits<double>::max());
            for (size_t i = 0; i < n_fat; ++i) {
                for (int idx : fat_subjets[i]) {
                    if (idx < 0)
                        continue;
                    const double dphi = ROOT::Math::VectorUtil::Phi_mpi_pi(SubJet_phi[idx] - FatJet_phi[i]);
                    const double deta = SubJet_eta[idx] - FatJet_eta[i];
                    const double dr2 = dphi * dphi + deta * deta;
                    if (dr2 < parent_dr2[idx]) {
                        parent_dr2[idx] = dr2;
                        parent[idx] = static_cast<int>(i);
                    }
                }
            }

            // Subjets with the current JEC.
            RVecF sub_pt(SubJet_pt), sub_mass(SubJet_mass);
            if (reapply_jec) {
                for (int k = 0; k < n_sub; ++k) {
                    const float raw = 1.f - SubJet_rawFactor[k];
                    const float pt_raw = SubJet_pt[k] * raw;
                    const float jec = evaluateSubJetJEC(pt_raw, SubJet_eta[k], SubJet_phi[k], run);
                    sub_pt[k] = pt_raw * jec;
                    sub_mass[k] = SubJet_mass[k] * raw * jec;
                }
            }

            SubJetShifts result;
            for (auto const& [key, fat_jer] : jer_factors) {
                const auto& [unc_source, unc_scale] = key;
                const bool is_jes = unc_source != UncSource::Central && unc_source != UncSource::JER;
                Correction::Ref jes_unc;
                if (is_jes)
                    jes_unc = corrset_->at(unc_map_.at(unc_source));

                RVecLV sub_p4(n_sub);
                for (int k = 0; k < n_sub; ++k) {
                    float pt = sub_pt[k];
                    float mass = sub_mass[k];
                    if (pt <= 0.f)
                        continue;  // left as a null vector and out of the soft-drop mass
                    if (parent[k] >= 0) {
                        pt *= fat_jer[parent[k]];
                        mass *= fat_jer[parent[k]];
                    }
                    if (is_jes) {
                        const float sf = 1.f + static_cast<int>(unc_scale) * jes_unc->evaluate({SubJet_eta[k], pt});
                        pt *= sf;
                        mass *= sf;
                    }
                    sub_p4[k] = LorentzVectorM(pt, SubJet_eta[k], SubJet_phi[k], mass);
                }

                RVecF msd(FatJet_msoftdrop);
                for (size_t i = 0; i < n_fat; ++i) {
                    LorentzVectorM sum;
                    bool any = false;
                    for (int idx : fat_subjets[i]) {
                        if (idx >= 0) {
                            sum += sub_p4[idx];
                            any = true;
                        }
                    }
                    if (any)
                        msd[i] = sum.M();
                }

                result.subjet_p4.insert({key, sub_p4});
                result.softdrop_mass.insert({key, msd});
            }
            return result;
        }

        RVecF GetResolutions(RVecF pt, RVecF mass, RVecF const& raw_factor, RVecF const& eta, float rho) const {
            size_t sz = pt.size();
            RVecF res(sz);
            for (size_t i = 0; i < sz; ++i) {
                pt[i] *= 1.0 - raw_factor[i];
                mass[i] *= 1.0 - raw_factor[i];
                float jer_pt_res = corr_jer_res_->evaluate({eta[i], pt[i], rho});
                res[i] = jer_pt_res;
            }
            return res;
        }

      private:
        std::map<UncSource, std::string> unc_map_;
        std::unique_ptr<CorrectionSet> corrset_;
        Correction::Ref jersmear_corr_;  // aka shared_ptr<Correction const>, sizeof = 8
        Correction::Ref corr_l1_;
        Correction::Ref corr_l2_;
        Correction::Ref corr_l2l3res_;
        Correction::Ref corr_jer_sf_;
        Correction::Ref corr_jer_sfUnc_;
        Correction::Ref corr_jer_res_;
        CompoundCorrection::Ref cmpd_corr_;
        std::vector<std::pair<Correction::Ref, bool>> subjet_jec_levels_;  // level, is L2L3Residual
        std::map<UncSource, std::string> fat_unc_map_;
        std::unique_ptr<CorrectionSet> fat_corrset_;
        Correction::Ref fat_jersmear_corr_;  // aka shared_ptr<Correction const>, sizeof = 8
        Correction::Ref fat_corr_jer_sf_;
        Correction::Ref fat_corr_jer_sfUnc_;
        Correction::Ref fat_corr_jer_res_;
        CompoundCorrection::Ref fat_cmpd_corr_;
        bool is_data_;
        std::string year_;
        bool use_cmpd_jec_;

        inline static const std::map<UncSource, std::string> unc_map_total = {{UncSource::Total, "Total"},
                                                                              {UncSource::JER, "JER"}};

        inline static const std::map<UncSource, bool> year_dep_map = {{UncSource::Central, false},
                                                                      {UncSource::JER, false},
                                                                      {UncSource::Total, false},
                                                                      {UncSource::RelativeBal, false},
                                                                      {UncSource::HF, false},
                                                                      {UncSource::BBEC1, false},
                                                                      {UncSource::EC2, false},
                                                                      {UncSource::Absolute, false},
                                                                      {UncSource::FlavorQCD, false},
                                                                      {UncSource::BBEC1_year, true},
                                                                      {UncSource::Absolute_year, true},
                                                                      {UncSource::EC2_year, true},
                                                                      {UncSource::HF_year, true},
                                                                      {UncSource::RelativeSample_year, true}};

        inline static const std::map<UncSource, std::string> unc_map_regrouped = {
            {UncSource::JER, "JER"},
            {UncSource::RelativeBal, "Regrouped_RelativeBal"},
            {UncSource::HF, "Regrouped_HF"},
            {UncSource::BBEC1, "Regrouped_BBEC1"},
            {UncSource::EC2, "Regrouped_EC2"},
            {UncSource::Absolute, "Regrouped_Absolute"},
            {UncSource::FlavorQCD, "Regrouped_FlavorQCD"},
            {UncSource::BBEC1_year, "Regrouped_BBEC1"},
            {UncSource::Absolute_year, "Regrouped_Absolute"},
            {UncSource::EC2_year, "Regrouped_EC2"},
            {UncSource::HF_year, "Regrouped_HF"},
            {UncSource::RelativeSample_year, "Regrouped_RelativeSample"}};
    };

}  // namespace correction