#pragma once

#include "correction.h"
#include "corrections.h"

namespace correction {
    namespace MuonFsrRecoveryProvider {
        template <typename EleIdxVec>
        inline bool passes_fsr_selection(float mu_pt,
                                         float mu_eta,
                                         float mu_phi,
                                         int mu_fsrIdx,
                                         const RVecF& fsr_pt,
                                         const RVecF& fsr_eta,
                                         const RVecF& fsr_phi,
                                         const RVecF& fsr_dROverEt2,
                                         const RVecF& fsr_relIso03,
                                         const EleIdxVec& fsr_electronIdx,
                                         float min_fsr_pt = 2.0f,
                                         float max_dR = 0.4f,
                                         float max_relIso03 = 1.8f,
                                         float max_pt_ratio = 0.4f,
                                         float max_dROverEt2 = 0.012f) {
            if (mu_fsrIdx < 0 || static_cast<size_t>(mu_fsrIdx) >= fsr_pt.size()) {
                return false;
            }
            if (fsr_pt[mu_fsrIdx] <= min_fsr_pt) {
                return false;
            }
            const float deltaR_mu_fsr = ROOT::VecOps::DeltaR(mu_eta, fsr_eta[mu_fsrIdx], mu_phi, fsr_phi[mu_fsrIdx]);
            if (!(deltaR_mu_fsr > 0.0001f && deltaR_mu_fsr < max_dR)) {
                return false;
            }
            if (static_cast<int>(fsr_electronIdx[mu_fsrIdx]) != -1) {
                return false;
            }
            if (mu_pt <= 0.f || fsr_pt[mu_fsrIdx] / mu_pt >= max_pt_ratio) {
                return false;
            }
            if (fsr_dROverEt2[mu_fsrIdx] >= max_dROverEt2) {
                return false;
            }
            if (fsr_relIso03[mu_fsrIdx] >= max_relIso03) {
                return false;
            }
            return true;
        }

        template <typename EleIdxVec>
        LorentzVectorM fsr_corrected_p4(float mu_pt,
                                        float mu_eta,
                                        float mu_phi,
                                        float mu_mass,
                                        int mu_fsrIdx,
                                        const RVecF& fsr_pt,
                                        const RVecF& fsr_eta,
                                        const RVecF& fsr_phi,
                                        const RVecF& fsr_dROverEt2,
                                        const RVecF& fsr_relIso03,
                                        const EleIdxVec& fsr_electronIdx,
                                        float min_fsr_pt = 2.0f,
                                        float max_dR = 0.4f,
                                        float max_relIso03 = 1.8f,
                                        float max_pt_ratio = 0.4f,
                                        float max_dROverEt2 = 0.012f) {
            LorentzVectorM res{mu_pt, mu_eta, mu_phi, mu_mass};

            if (!passes_fsr_selection(mu_pt,
                                      mu_eta,
                                      mu_phi,
                                      mu_fsrIdx,
                                      fsr_pt,
                                      fsr_eta,
                                      fsr_phi,
                                      fsr_dROverEt2,
                                      fsr_relIso03,
                                      fsr_electronIdx,
                                      min_fsr_pt,
                                      max_dR,
                                      max_relIso03,
                                      max_pt_ratio,
                                      max_dROverEt2)) {
                return res;
            }

            res += LorentzVectorM{fsr_pt[mu_fsrIdx], fsr_eta[mu_fsrIdx], fsr_phi[mu_fsrIdx], 0.0};

            return res;
        }

        template <typename IdxVec, typename EleIdxVec>
        RVecLV fsr_corrected_p4(const RVecF& mu_pt,
                                const RVecF& mu_eta,
                                const RVecF& mu_phi,
                                const RVecF& mu_mass,
                                const IdxVec& mu_fsrIdx,
                                const RVecF& fsr_pt,
                                const RVecF& fsr_eta,
                                const RVecF& fsr_phi,
                                const RVecF& fsr_dROverEt2,
                                const RVecF& fsr_relIso03,
                                const EleIdxVec& fsr_electronIdx,
                                float min_fsr_pt = 2.0f,
                                float max_dR = 0.4f,
                                float max_relIso03 = 1.8f,
                                float max_pt_ratio = 0.4f,
                                float max_dROverEt2 = 0.012f) {
            RVecLV res_vec(mu_pt.size());
            for (size_t i = 0; i < mu_pt.size(); ++i) {
                res_vec[i] = fsr_corrected_p4(mu_pt[i],
                                              mu_eta[i],
                                              mu_phi[i],
                                              mu_mass[i],
                                              static_cast<int>(mu_fsrIdx[i]),
                                              fsr_pt,
                                              fsr_eta,
                                              fsr_phi,
                                              fsr_dROverEt2,
                                              fsr_relIso03,
                                              fsr_electronIdx,
                                              min_fsr_pt,
                                              max_dR,
                                              max_relIso03,
                                              max_pt_ratio,
                                              max_dROverEt2);
            }
            return res_vec;
        }

        // Recompute PF relative isolation (dR < 0.4 cone) after subtracting any recovered FSR photon
        // lying inside the isolation cone (dR < 0.4), using raw NanoAOD muon pT to recover the
        // absolute isolation sum and normalizing by the pre-FSR ScaRe-corrected muon pT.
        template <typename IdxVec, typename EleIdxVec>
        RVecF fsr_corrected_pfRelIso04(const RVecF& mu_pt_scare,
                                       const RVecF& mu_eta,
                                       const RVecF& mu_phi,
                                       const RVecF& mu_pt_nano,
                                       const RVecF& mu_pfRelIso04_all,
                                       const IdxVec& mu_fsrIdx,
                                       const RVecF& fsr_pt,
                                       const RVecF& fsr_eta,
                                       const RVecF& fsr_phi,
                                       const RVecF& fsr_dROverEt2,
                                       const RVecF& fsr_relIso03,
                                       const EleIdxVec& fsr_electronIdx,
                                       float min_fsr_pt = 2.0f,
                                       float max_dR = 0.4f,
                                       float max_relIso03 = 1.8f,
                                       float max_pt_ratio = 0.4f,
                                       float max_dROverEt2 = 0.012f,
                                       float iso_cone_dR = 0.4f) {
            RVecF res_vec(mu_pt_scare.size());
            for (size_t i = 0; i < mu_pt_scare.size(); ++i) {
                const float pt_den = mu_pt_scare[i];
                if (pt_den <= 0.f) {
                    res_vec[i] = mu_pfRelIso04_all[i];
                    continue;
                }
                float abs_iso = mu_pfRelIso04_all[i] * mu_pt_nano[i];
                const int fidx = static_cast<int>(mu_fsrIdx[i]);
                if (passes_fsr_selection(pt_den,
                                         mu_eta[i],
                                         mu_phi[i],
                                         fidx,
                                         fsr_pt,
                                         fsr_eta,
                                         fsr_phi,
                                         fsr_dROverEt2,
                                         fsr_relIso03,
                                         fsr_electronIdx,
                                         min_fsr_pt,
                                         max_dR,
                                         max_relIso03,
                                         max_pt_ratio,
                                         max_dROverEt2)) {
                    const float deltaR_mu_fsr =
                        ROOT::VecOps::DeltaR(mu_eta[i], fsr_eta[fidx], mu_phi[i], fsr_phi[fidx]);
                    if (deltaR_mu_fsr < iso_cone_dR) {
                        abs_iso = std::max(0.f, abs_iso - fsr_pt[fidx]);
                    }
                }
                res_vec[i] = abs_iso / pt_den;
            }
            return res_vec;
        }
    }  // namespace MuonFsrRecoveryProvider
}  // namespace correction