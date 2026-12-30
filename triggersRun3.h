#pragma once

#include <algorithm>

#include "correction.h"
#include "corrections.h"

namespace correction {

    class TrigCorrProvider {
      public:
        enum class UncSource : int {
            Central = -1,
            IsoMu24 = 0,
            singleEle = 1,
            ditau_DM0 = 2,
            ditau_DM1 = 3,
            ditau_3Prong = 4,
        };
        static const std::string& getDiTauScaleStr(UncScale scale) {
            static const std::map<UncScale, std::string> diTau_names = {
                {UncScale::Down, "down"},
                {UncScale::Central, "nom"},
                {UncScale::Up, "up"},
            };
            return diTau_names.at(scale);
        }
        static const std::string& getEleEffScaleStr(UncScale scale) {
            static const std::map<UncScale, std::string> ele_names = {
                {UncScale::Down, "down"},
                {UncScale::Central, "nom"},
                {UncScale::Up, "up"},
            };
            return ele_names.at(scale);
        }
        static const std::string& getMuScaleStr(UncScale scale) {
            static const std::map<UncScale, std::string> mu_names = {
                {UncScale::Down, "systdown"},
                {UncScale::Central, "nominal"},
                {UncScale::Up, "systup"},
            };
            return mu_names.at(scale);
        }
        static const std::string& getEleScaleStr(UncScale scale) {
            static const std::map<UncScale, std::string> ele_names = {
                {UncScale::Down, "sfdown"},
                {UncScale::Central, "sf"},
                {UncScale::Up, "sfup"},
            };
            return ele_names.at(scale);
        }
        static const std::string& getTauScaleStr(UncScale scale) {
            static const std::map<UncScale, std::string> tau_names = {
                {UncScale::Down, "down"},
                {UncScale::Central, "nom"},
                {UncScale::Up, "up"},
            };
            return tau_names.at(scale);
        }

        static bool sourceApplies_tau(UncSource source, int Tau_decayMode) {
            if (source == UncSource::ditau_DM0 && Tau_decayMode == 0)
                return true;
            if (source == UncSource::ditau_DM1 && Tau_decayMode == 1)
                return true;
            if (source == UncSource::ditau_3Prong && (Tau_decayMode == 10 || Tau_decayMode == 11))
                return true;
            return false;
        }

        using wpsMapType = std::map<Channel, std::vector<std::pair<std::string, int> > >;
        static bool isTwoProngDM(int dm) {
            static const std::set<int> twoProngDMs = {5, 6};
            return twoProngDMs.count(dm);
        }

        // TrigCorrProvider(const std::string& muon_trg_file, const std::string& ele_trg_file, const std::string& tau_trg_file, const std::string& muon_trg_key, const std::string& ele_trg_key, const std::string& tau_trg_key, const std::string& era) :
        // // TrigCorrProvider(const std::string& muon_trg_file, const std::string& ele_trg_file, const std::string& muon_trg_key, const std::string& ele_trg_key, const std::string& era) :
        //     mutrgcorrections_(CorrectionSet::from_file(muon_trg_file)),
        //     etrgcorrections_(CorrectionSet::from_file(ele_trg_file)),
        //     tautrgcorrections_(CorrectionSet::from_file(tau_trg_file))
        // {
        //     if (era == "2022_Summer22" || era == "2022_Summer22EE" || era == "2023_Summer23" || era == "2023_Summer23BPix"){
        //         muTrgCorrections["Central"]=mutrgcorrections_->at(muon_trg_key);
        //         eleTrgCorrections["Central"]=etrgcorrections_->at(ele_trg_key);
        //         tauTrgCorrections["Central"]=tautrgcorrections_->at(tau_trg_key);
        //     } else {
        //        throw std::runtime_error("Era not supported");
        //     }
        // }

        TrigCorrProvider(const std::string& muon_trg_file,
                         const std::string& ele_trg_file,
                         const std::string& tau_trg_file,
                         const std::string& ditauJet_trg_file,
                         const std::string& etau_trg_file,
                         const std::string& mutau_trg_file,
                         const std::string& muon_trg_key_mc,
                         const std::string& muon_trg_key_data,
                         const std::string& mutau_trg_key_mc,
                         const std::string& mutau_trg_key_data,
                         const std::string& ele_trg_key_mc,
                         const std::string& ele_trg_key_data,
                         const std::string& tau_trg_key,
                         const std::string& jet_trg_key,
                         const std::string& campaign,
                         const std::string& muon_trg_sf_file = "",
                         const std::string& muon_trg_mceff_file = "")
            :  // TrigCorrProvider(const std::string& muon_trg_file, const std::string& ele_trg_file, const std::string& muon_trg_key, const std::string& ele_trg_key, const std::string& era) :
              mutrgcorrections_(CorrectionSet::from_file(muon_trg_file)),
              mutrg_sf_corrections_(muon_trg_sf_file.empty() ? nullptr : CorrectionSet::from_file(muon_trg_sf_file)),
              mutrg_mceff_corrections_(muon_trg_mceff_file.empty() ? nullptr
                                                                   : CorrectionSet::from_file(muon_trg_mceff_file)),
              etrgcorrections_(CorrectionSet::from_file(ele_trg_file)),
              tautrgcorrections_(CorrectionSet::from_file(tau_trg_file)),
              ditauJet_trgcorrections_(CorrectionSet::from_file(ditauJet_trg_file)),
              etau_trgcorrections_(CorrectionSet::from_file(etau_trg_file)),
              mutau_trgcorrections_(CorrectionSet::from_file(mutau_trg_file)) {
            if (campaign == "2022_Summer22" || campaign == "2022_Summer22EE" || campaign == "2023_Summer23" ||
                campaign == "2023_Summer23BPix" || campaign == "2024_Summer24" || campaign == "2025_Summer24" ||
                campaign == "2025_Winter25" || campaign == "2026_Summer24") {
                // Official MUO muon_Z.json.gz (signed eta, per-era) is used whenever the key is not a
                // legacy *_MCeff/*_DATAeff entry from the local wEff JSON.
                const bool is_mu_eff_key =
                    muon_trg_key_mc.size() >= 3 && muon_trg_key_mc.compare(muon_trg_key_mc.size() - 3, 3, "eff") == 0;
                mu_uses_sf_file_ = !is_mu_eff_key && static_cast<bool>(mutrg_sf_corrections_);
                if (muon_trg_key_mc != "None") {
                    if (mu_uses_sf_file_) {
                        muTrgCorrections["Central"] = mutrg_sf_corrections_->at(muon_trg_key_mc);
                        muTrgCorrections_Data["Central"] = mutrg_sf_corrections_->at(muon_trg_key_mc);
                        muTrgCorrections_Mc["Central"] = mutrg_mceff_corrections_
                                                             ? mutrg_mceff_corrections_->at(muon_trg_key_mc)
                                                             : mutrg_sf_corrections_->at(muon_trg_key_mc);
                    } else {
                        muTrgCorrections["Central"] = mutrgcorrections_->at(muon_trg_key_mc);
                        muTrgCorrections_Mc["Central"] = mutrgcorrections_->at(muon_trg_key_mc);
                    }
                }
                if (ele_trg_key_mc != "None")
                    eleTrgCorrections["Central"] = etrgcorrections_->at(ele_trg_key_mc);

                if (muon_trg_key_data != "None" && !mu_uses_sf_file_)
                    muTrgCorrections_Data["Central"] = mutrgcorrections_->at(muon_trg_key_data);
                if (tau_trg_key != "None")
                    tauTrgCorrections["Central"] = tautrgcorrections_->at(tau_trg_key);
                if (ele_trg_key_mc != "None")
                    eleTrgCorrections_Mc["Central"] = etrgcorrections_->at(ele_trg_key_mc);
                if (ele_trg_key_data != "None")
                    eleTrgCorrections_Data["Central"] = etrgcorrections_->at(ele_trg_key_data);
                if (jet_trg_key != "None")
                    ditauJet_trgCorrections["Central"] = ditauJet_trgcorrections_->at(jet_trg_key);
                if (ele_trg_key_mc != "None")
                    etau_trgCorrections_Mc["Central"] = etau_trgcorrections_->at(ele_trg_key_mc);
                if (ele_trg_key_data != "None")
                    etau_trgCorrections_Data["Central"] = etau_trgcorrections_->at(ele_trg_key_data);
                if (mutau_trg_key_mc != "None")
                    mutau_trgCorrections_Mc["Central"] = mutau_trgcorrections_->at(mutau_trg_key_mc);
                if (mutau_trg_key_data != "None")
                    mutau_trgCorrections_Data["Central"] = mutau_trgcorrections_->at(mutau_trg_key_data);
            } else {
                throw std::runtime_error("Era not supported");
            }
        }

        float getEff_singleEle(const LorentzVectorM& part_p4,
                               const int& part_decayMode,
                               std::string year,
                               std::string trg_name,
                               std::string ele_input,
                               std::string Working_Point,
                               UncSource source,
                               UncScale scale,
                               std::string datatype) const {
            float eff = 1;
            const std::string& scale_str = getEleEffScaleStr(scale);
            if (datatype == "data") {
                eff = eleTrgCorrections_Data.at(getUncSourceName(source))
                          ->evaluate({year, scale_str, ele_input, part_p4.Eta(), part_p4.Pt()});
            } else if (datatype == "mc") {
                eff = eleTrgCorrections_Mc.at(getUncSourceName(source))
                          ->evaluate({year, scale_str, ele_input, part_p4.Eta(), part_p4.Pt()});
            } else {
                throw std::runtime_error("Unknown datatype");
            }
            return eff;
        }

        float getEff_ditau(const LorentzVectorM& part_p4,
                           const int& part_decayMode,
                           std::string year,
                           std::string trg_name,
                           std::string ele_input,
                           std::string Working_Point,
                           UncSource source,
                           UncScale scale,
                           std::string datatype) const {
            float eff = 1;
            const std::string& scale_str = getDiTauScaleStr(scale);
            if (datatype == "data") {
                eff = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), part_decayMode, trg_name, Working_Point, "eff_data", scale_str});
            } else if (datatype == "mc") {
                eff = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), part_decayMode, trg_name, Working_Point, "eff_mc", scale_str});
            } else {
                throw std::runtime_error("Unknown datatype");
            }
            return eff;
        }

        static float evalMuTrgEff(const Correction::Ref& corr,
                                  const Correction::Ref* mceff_corr,
                                  const LorentzVectorM& part_p4,
                                  UncScale scale,
                                  const std::string& datatype,
                                  bool clamp_inputs) {
            const bool use_abseta = !corr->inputs().empty() && corr->inputs()[0].name() == "abseta";
            double eta_val = use_abseta ? std::abs(part_p4.Eta()) : static_cast<double>(part_p4.Eta());
            double pt = part_p4.Pt();
            if (clamp_inputs) {
                eta_val = use_abseta ? clampToRange(eta_val, 0., 2.4) : clampToRange(eta_val, -2.4, 2.4);
                pt = clampToRange(pt, 26., std::numeric_limits<double>::infinity());
            }
            if (use_abseta) {
                return corr->evaluate({eta_val, pt, getMuScaleStr(scale)});
            }
            // Official Run 3 muon_Z.json.gz stores nominal_DATAeff/nominal_MCeff for 2022-2024;
            // 2025/2026 share Summer24 MC (passed via mceff_corr) and scale it by nominal +/- syst
            // so the 1-leg limit reproduces SF +/- syst identically and preserves data/MC syst cancellation.
            const double mc_eff = (mceff_corr ? *mceff_corr : corr)->evaluate({eta_val, pt, "nominal_MCeff"});
            if (datatype == "mc")
                return mc_eff;
            if (datatype == "data") {
                const double data_nom = mceff_corr ? (corr->evaluate({eta_val, pt, "nominal"}) * mc_eff)
                                                   : corr->evaluate({eta_val, pt, "nominal_DATAeff"});
                if (scale == UncScale::Central)
                    return std::clamp(data_nom, 0.0, 1.0);
                const double syst = corr->evaluate({eta_val, pt, "syst"});
                return std::clamp(data_nom + static_cast<int>(scale) * syst * mc_eff, 0.0, 1.0);
            }
            throw std::runtime_error("Unknown datatype");
        }

        float getEff_singleMu(const LorentzVectorM& part_p4,
                              const int& part_decayMode,
                              std::string year,
                              std::string trg_name,
                              std::string ele_input,
                              std::string Working_Point,
                              UncSource source,
                              UncScale scale,
                              std::string datatype,
                              bool clamp_inputs = false) const {
            const std::string src = getUncSourceName(source);
            if (mu_uses_sf_file_) {
                const Correction::Ref* mceff_ptr = mutrg_mceff_corrections_ ? &muTrgCorrections_Mc.at(src) : nullptr;
                return evalMuTrgEff(muTrgCorrections.at(src), mceff_ptr, part_p4, scale, datatype, clamp_inputs);
            }
            if (datatype == "data") {
                return evalMuTrgEff(muTrgCorrections_Data.at(src), nullptr, part_p4, scale, datatype, clamp_inputs);
            } else if (datatype == "mc") {
                return evalMuTrgEff(muTrgCorrections_Mc.at(src), nullptr, part_p4, scale, datatype, clamp_inputs);
            } else {
                throw std::runtime_error("Unknown datatype");
            }
        }

        float getEff_singleIsoMu_key(const LorentzVectorM& part_p4,
                                     const std::string& corr_key,
                                     UncScale scale,
                                     const std::string& datatype,
                                     bool clamp_inputs = false) const {
            const auto& cset = mutrg_sf_corrections_ ? *mutrg_sf_corrections_ : *mutrgcorrections_;
            const auto corr = cset.at(corr_key);
            Correction::Ref mceff_ref;
            const Correction::Ref* mceff_ptr = nullptr;
            if (mutrg_mceff_corrections_) {
                mceff_ref = mutrg_mceff_corrections_->at(corr_key);
                mceff_ptr = &mceff_ref;
            }
            return evalMuTrgEff(corr, mceff_ptr, part_p4, scale, datatype, clamp_inputs);
        }

        float getEff_etau_leg_e(const LorentzVectorM& part_p4,
                                const int& part_decayMode,
                                std::string year,
                                std::string trg_name,
                                std::string ele_input,
                                std::string Working_Point,
                                UncSource source,
                                UncScale scale,
                                std::string datatype) const {
            float eff = 1;
            const std::string& scale_str = getEleEffScaleStr(scale);
            Working_Point = "HLT_SF_Ele24_TightID";
            if (datatype == "data") {
                eff = etau_trgCorrections_Data.at(getUncSourceName(source))
                          ->evaluate({year, scale_str, ele_input, part_p4.Eta(), part_p4.Pt()});
            } else if (datatype == "mc") {
                eff = etau_trgCorrections_Mc.at(getUncSourceName(source))
                          ->evaluate({year, scale_str, ele_input, part_p4.Eta(), part_p4.Pt()});
            } else {
                throw std::runtime_error("Unknown datatype");
            }
            return eff;
        }

        float getEff_etau_leg_tau(const LorentzVectorM& part_p4,
                                  const int& part_decayMode,
                                  std::string year,
                                  std::string trg_name,
                                  std::string ele_input,
                                  std::string Working_Point,
                                  UncSource source,
                                  UncScale scale,
                                  std::string datatype) const {
            float eff = 1;
            const std::string& scale_str = getDiTauScaleStr(scale);
            if (datatype == "data") {
                eff = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), part_decayMode, trg_name, Working_Point, "eff_data", scale_str});
            } else if (datatype == "mc") {
                eff = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), part_decayMode, trg_name, Working_Point, "eff_mc", scale_str});
            } else {
                throw std::runtime_error("Unknown datatype");
            }
            return eff;
        }

        float getEff_mutau_leg_mu(const LorentzVectorM& part_p4,
                                  const int& part_decayMode,
                                  std::string year,
                                  std::string trg_name,
                                  std::string ele_input,
                                  std::string Working_Point,
                                  UncSource source,
                                  UncScale scale,
                                  std::string datatype) const {
            float eff = 1;
            const std::string& scale_str = getMuScaleStr(scale);
            if (datatype == "data") {
                eff = mutau_trgCorrections_Data.at(getUncSourceName(source))
                          ->evaluate({abs(part_p4.Eta()), part_p4.Pt(), scale_str});
            } else if (datatype == "mc") {
                eff = mutau_trgCorrections_Mc.at(getUncSourceName(source))
                          ->evaluate({abs(part_p4.Eta()), part_p4.Pt(), scale_str});
            } else {
                throw std::runtime_error("Unknown datatype");
            }
            return eff;
        }

        float getEff_mutau_leg_tau(const LorentzVectorM& part_p4,
                                   const int& part_decayMode,
                                   std::string year,
                                   std::string trg_name,
                                   std::string ele_input,
                                   std::string Working_Point,
                                   UncSource source,
                                   UncScale scale,
                                   std::string datatype) const {
            float eff = 1;
            const std::string& scale_str = getDiTauScaleStr(scale);
            if (datatype == "data") {
                eff = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), part_decayMode, trg_name, Working_Point, "eff_data", scale_str});
            } else if (datatype == "mc") {
                eff = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), part_decayMode, trg_name, Working_Point, "eff_mc", scale_str});
            } else {
                throw std::runtime_error("Unknown datatype");
            }
            return eff;
        }

        float getEff_ditaujet_leg_jet(const LorentzVectorM& part_p4,
                                      const int& part_decayMode,
                                      std::string year,
                                      std::string trg_name,
                                      std::string ele_input,
                                      std::string Working_Point,
                                      UncSource source,
                                      UncScale scale,
                                      std::string datatype) const {
            float eff = 1;
            const std::string& scale_str = getDiTauScaleStr(scale);
            if (datatype == "data") {
                eff = ditauJet_trgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), abs(part_p4.Eta()), scale_str, "data"});
            } else if (datatype == "mc") {
                eff = ditauJet_trgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), abs(part_p4.Eta()), scale_str, "mc"});
            } else {
                throw std::runtime_error("Unknown datatype");
            }
            return eff;
        }

        float getEff_ditaujet_leg_tau(const LorentzVectorM& part_p4,
                                      const int& part_decayMode,
                                      std::string year,
                                      std::string trg_name,
                                      std::string ele_input,
                                      std::string Working_Point,
                                      UncSource source,
                                      UncScale scale,
                                      std::string datatype) const {
            float eff = 1;
            const std::string& scale_str = getDiTauScaleStr(scale);
            if (datatype == "data") {
                eff = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), part_decayMode, trg_name, Working_Point, "eff_data", scale_str});
            } else if (datatype == "mc") {
                eff = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), part_decayMode, trg_name, Working_Point, "eff_mc", scale_str});
            } else {
                throw std::runtime_error("Unknown datatype");
            }
            return eff;
        }

        float getSF_singleEleWpTight(const LorentzVectorM& part_p4,
                                     std::string year,
                                     UncSource source,
                                     UncScale scale) const {
            float corr_SF = 1;
            const std::string& scale_str = getEleScaleStr(scale);
            std::string Working_Point = "HLT_SF_Ele30_MVAiso80ID";
            corr_SF = eleTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({year, scale_str, Working_Point, part_p4.Eta(), part_p4.Pt()});
            return corr_SF;
        }
        static float evalMuTrgSF(const Correction::Ref& corr,
                                 const LorentzVectorM& part_p4,
                                 UncScale scale,
                                 bool clamp_inputs) {
            // IsoMu24 SF binning: eta in [-2.4, 2.4) (official muon_Z.json.gz) or |eta| in [0, 2.4)
            // (legacy abseta maps), pt in [26, inf), flow "error".
            // Only shifted trees clamp; central inputs are exact and must stay strict.
            const bool use_abseta = !corr->inputs().empty() && corr->inputs()[0].name() == "abseta";
            double eta_val = use_abseta ? std::abs(part_p4.Eta()) : static_cast<double>(part_p4.Eta());
            double pt = part_p4.Pt();
            if (clamp_inputs) {
                eta_val = use_abseta ? clampToRange(eta_val, 0., 2.4) : clampToRange(eta_val, -2.4, 2.4);
                pt = clampToRange(pt, 26., std::numeric_limits<double>::infinity());
            }
            if (!use_abseta) {
                // Official Run 3 muon_Z.json.gz defines systup = nominal + syst and systdown = nominal - syst
                // bit-identically across all bins, while 2025/2026 omits the 'systdown' key in one bin of
                // NUM_IsoMu24_DEN_CutBasedIdMedium_and_PFIsoMedium; evaluate nominal +/- syst directly.
                const double nom = corr->evaluate({eta_val, pt, "nominal"});
                if (scale == UncScale::Central)
                    return nom;
                const double syst = corr->evaluate({eta_val, pt, "syst"});
                return nom + static_cast<int>(scale) * syst;
            }
            return corr->evaluate({eta_val, pt, getMuScaleStr(scale)});
        }
        float getSF_singleIsoMu(const LorentzVectorM& part_p4,
                                std::string year,
                                UncSource source,
                                UncScale scale,
                                bool clamp_inputs = false) const {
            return evalMuTrgSF(muTrgCorrections.at(getUncSourceName(source)), part_p4, scale, clamp_inputs);
        }
        float getSF_singleIsoMu_key(const LorentzVectorM& part_p4,
                                    const std::string& corr_key,
                                    UncScale scale,
                                    bool clamp_inputs = false) const {
            const auto& cset = mutrg_sf_corrections_ ? *mutrg_sf_corrections_ : *mutrgcorrections_;
            return evalMuTrgSF(cset.at(corr_key), part_p4, scale, clamp_inputs);
        }
        float getSF_ditau(const LorentzVectorM& part_p4,
                          std::string year,
                          int Tau_decayMode,
                          std::string trigtype,
                          std::string wp,
                          std::string corrtype,
                          UncSource source,
                          UncScale scale) const {
            float corr_SF = 1;
            const UncScale tau_scale = sourceApplies_tau(source, Tau_decayMode) ? scale : UncScale::Central;
            const std::string& scale_str = getTauScaleStr(tau_scale);
            corr_SF = tauTrgCorrections.at(getUncSourceName(source))
                          ->evaluate({part_p4.Pt(), Tau_decayMode, trigtype, wp, corrtype, scale_str});
            return corr_SF;
        }

      private:
        static std::string getUncSourceName(UncSource source) {
            std::string sourcename = "Central";
            if (source == UncSource::IsoMu24)
                sourcename = "Central";  //Still get from the central Key, maybe rename later
            if (source == UncSource::singleEle)
                sourcename = "Central";  //Still get from the central Key, maybe rename later
            if (source == UncSource::ditau_DM0)
                sourcename = "Central";  //Still get from the central Key, maybe rename later
            if (source == UncSource::ditau_DM1)
                sourcename = "Central";  //Still get from the central Key, maybe rename later
            if (source == UncSource::ditau_3Prong)
                sourcename = "Central";  //Still get from the central Key, maybe rename later

            //(if source==SourceName) sourcename = SourceName
            return sourcename;
        }

      private:
        std::unique_ptr<CorrectionSet> mutrgcorrections_, mutrg_sf_corrections_, mutrg_mceff_corrections_,
            etrgcorrections_, tautrgcorrections_, ditauJet_trgcorrections_, etau_trgcorrections_, mutau_trgcorrections_;
        std::map<std::string, Correction::Ref> muTrgCorrections, eleTrgCorrections, eleTrgCorrections_Mc,
            eleTrgCorrections_Data, tauTrgCorrections, ditauJet_trgCorrections, etau_trgCorrections_Mc,
            etau_trgCorrections_Data, mutau_trgCorrections_Mc, mutau_trgCorrections_Data, muTrgCorrections_Mc,
            muTrgCorrections_Data;
        bool mu_uses_sf_file_ = false;
        const std::string campaign_;
    };

}  // namespace correction