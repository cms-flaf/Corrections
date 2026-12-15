#pragma once

// AK8 jet mass scale (JMS) and resolution (JMR) variations for DNN-regressed masses.
//
// JMAR recommendation for DNN-regressed masses: no central JMS or JMR correction, conservative
// uncertainties of 2% (JMS) and 3% (JMR). Implemented for the Run 3 ParticleNet regression,
// FatJet_particleNet_massCorr, a factor on the JEC-corrected mass. The GlobalParT-3 regressions
// of NanoAOD v15 are factors on the raw mass instead and are not supported here.
// https://cms-jme-jmar.docs.cern.ch/recommendations/jet-mass/
// Supporting Run 2 study: L. Giannini, JMAR meeting 22 April 2024 ("PNet W MD tagger and PNet
// mass calibration for VBS VVH in Run 2 UL"). There the 3% JMR is an additional Gaussian
// smearing of the mass with a relative width of 3%.
//
// JMR uses the hybrid method of the AK4/AK8 JER smearing (JME), applied to the regressed mass
// m = FatJet_mass x FatJet_particleNet_massCorr with the regression target as the true mass:
//   - jets with a reference mass m_ref within 3 sigma (sigma = relative core resolution of the
//     regressed mass, measured in MC) are scaled: m' = m_ref + sf (m - m_ref);
//   - other jets are smeared: m' = m (1 + sigma sqrt(sf^2 - 1) N(0, 1)) = m (1 + jmr N(0, 1)),
//     up only.
// The 3% widening in quadrature gives sf_up = sqrt(1 + (jmr / sigma)^2); sf_down = 2 - sf_up,
// so for matched jets m(up) + m(down) = 2 m.
//
// Reference mass (the regression target):
//   - the generated top mass, if a hadronic top has b, q and q' within dR < 0.8 of the jet;
//   - else the generated H/W/Z mass, if a hadronic H/W/Z has both quarks within dR < 0.8;
//     a resonance counts only with a finite generated mass above min_ref_mass (an off-shell
//     W* -> q q' of a few GeV is skipped, so a later resonance or the gen jet can match);
//   - else the generated soft-drop mass of the matched GenJetAK8 (FatJet_genJetAK8Idx), the
//     4-vector sum of its soft-drop subjets (if above min_ref_mass). SubGenJetAK8 is the flat
//     list of the subjets of all GenJetAK8 (two at most each) with no link to their gen jet:
//     a subjet is taken if it lies within dR < 0.8 of this gen jet and this gen jet is its
//     closest one, and of those the two closest are kept;
//   - else none (unmatched).
//
// Only the mass of the four-vector changes: pt, eta and phi are kept. A relative shift of
// FatJet_mass is the same relative shift of the regressed mass.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "corrections.h"

namespace correction {

    namespace fatjet_mass {

        // splitmix64: a portable 64-bit mixer, so the smearing does not depend on the
        // standard library's distribution implementation or on the node.
        inline uint64_t mix64(uint64_t x) {
            x += 0x9E3779B97F4A7C15ULL;
            x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
            x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
            return x ^ (x >> 31);
        }

        // Uniform in (0, 1), never 0 (53 random bits).
        inline double toUnit(uint64_t x) { return (static_cast<double>(x >> 11) + 0.5) * 0x1.0p-53; }

        // Standard normal number fixed by (run, lumi, event, jet index): the same in every
        // tree, job and re-run of the same event.
        inline double gaussian(uint32_t run, uint32_t lumi, uint64_t event, size_t jet_index) {
            static constexpr uint64_t salt = 0x4A4D52534D454152ULL;  // "JMRSMEAR"
            uint64_t h = mix64(salt ^ event);
            h = mix64(h ^ (static_cast<uint64_t>(run) << 32 | lumi));
            h = mix64(h ^ static_cast<uint64_t>(jet_index));
            const double u1 = toUnit(h);
            const double u2 = toUnit(mix64(h));
            return std::sqrt(-2. * std::log(u1)) * std::cos(2. * M_PI * u2);
        }

        inline RVecLV scaleMass(const RVecLV& p4, double factor) {
            RVecLV out(p4.size());
            for (size_t i = 0; i < p4.size(); ++i)
                out[i] = LorentzVectorM(p4[i].pt(), p4[i].eta(), p4[i].phi(), p4[i].mass() * factor);
            return out;
        }

        inline double deltaR2(double eta1, double phi1, double eta2, double phi2) {
            const double dphi = std::remainder(phi1 - phi2, 2. * M_PI);
            const double deta = eta1 - eta2;
            return deta * deta + dphi * dphi;
        }

        enum class RefType : int { None = 0, Resonant = 1, GenJet = 2 };

        struct Reference {
            double mass = 0.;
            RefType type = RefType::None;
        };

        // Hadronic tops and H/W/Z with the generator indices of their quark decay products.
        struct GenResonances {
            std::vector<std::pair<size_t, std::vector<size_t>>> tops, bosons;
        };

        template <typename IdxVec>
        GenResonances findResonances(const RVecI& pdg, const IdxVec& mother) {
            GenResonances res;
            const size_t n = pdg.size();
            auto absPdg = [&](int i) { return std::abs(pdg[i]); };
            // quark daughters of each decaying t/H/W/Z copy
            std::vector<std::vector<size_t>> quarks(n);
            for (size_t i = 0; i < n; ++i) {
                const int m = mother[i];
                if (m < 0 || static_cast<size_t>(m) >= n || absPdg(i) < 1 || absPdg(i) > 5)
                    continue;
                const int am = absPdg(m);
                if (am == 6 || am == 23 || am == 24 || am == 25)
                    quarks[m].push_back(i);
            }
            // top -> b + W(-> q q'): walk from the decaying W up its copies to the top
            std::vector<std::vector<size_t>> top_products(n);
            for (size_t w = 0; w < n; ++w) {
                if (absPdg(w) != 24 || quarks[w].size() != 2)
                    continue;
                int a = mother[w];
                // bounded walk: a malformed (cyclic) mother chain cannot loop forever
                for (size_t steps = 0; a >= 0 && static_cast<size_t>(a) < n && absPdg(a) == 24 && steps < n; ++steps)
                    a = mother[a];
                if (a >= 0 && static_cast<size_t>(a) < n && absPdg(a) == 6) {
                    for (size_t q : quarks[w])
                        top_products[a].push_back(q);
                }
            }
            for (size_t i = 0; i < n; ++i) {
                const int a = absPdg(i);
                if (a == 6) {
                    std::vector<size_t> products = top_products[i];
                    for (size_t q : quarks[i])
                        if (absPdg(q) == 5)
                            products.push_back(q);
                    if (products.size() == 3)
                        res.tops.emplace_back(i, products);
                } else if ((a == 23 || a == 24 || a == 25) && quarks[i].size() == 2) {
                    res.bosons.emplace_back(i, quarks[i]);
                }
            }
            return res;
        }

        // Regression target of each fat jet (see the header comment).
        template <typename IdxVec, typename GenIdxVec>
        std::vector<Reference> referenceMasses(const RVecLV& p4,
                                               const GenIdxVec& genJetIdx,
                                               const RVecI& gp_pdg,
                                               const IdxVec& gp_mother,
                                               const RVecF& gp_eta,
                                               const RVecF& gp_phi,
                                               const RVecF& gp_mass,
                                               const RVecF& gj_eta,
                                               const RVecF& gj_phi,
                                               const RVecF& sg_pt,
                                               const RVecF& sg_eta,
                                               const RVecF& sg_phi,
                                               const RVecF& sg_mass,
                                               double min_ref_mass) {
            static constexpr double dR2 = 0.8 * 0.8;
            const GenResonances res = findResonances(gp_pdg, gp_mother);
            std::vector<Reference> refs(p4.size());
            for (size_t j = 0; j < p4.size(); ++j) {
                const double eta = p4[j].eta(), phi = p4[j].phi();
                auto contained = [&](const std::vector<size_t>& products) {
                    for (size_t q : products)
                        if (deltaR2(gp_eta[q], gp_phi[q], eta, phi) >= dR2)
                            return false;
                    return true;
                };
                auto usable = [&](size_t r) { return std::isfinite(gp_mass[r]) && gp_mass[r] > min_ref_mass; };
                bool found = false;
                for (const auto& [t, products] : res.tops) {
                    if (usable(t) && contained(products)) {
                        refs[j] = {gp_mass[t], RefType::Resonant};
                        found = true;
                        break;
                    }
                }
                if (found)
                    continue;
                for (const auto& [b, products] : res.bosons) {
                    if (usable(b) && contained(products)) {
                        refs[j] = {gp_mass[b], RefType::Resonant};
                        found = true;
                        break;
                    }
                }
                if (found || j >= genJetIdx.size())
                    continue;
                const int g = genJetIdx[j];
                if (g < 0 || static_cast<size_t>(g) >= gj_eta.size())
                    continue;
                // the soft-drop subjets of gen jet g: within dR < 0.8 of it, closer to it than to
                // any other gen jet, the two closest
                std::vector<std::pair<double, size_t>> subjets;
                for (size_t s = 0; s < sg_pt.size(); ++s) {
                    const double d2 = deltaR2(sg_eta[s], sg_phi[s], gj_eta[g], gj_phi[g]);
                    if (d2 >= dR2)
                        continue;
                    bool closest = true;
                    for (size_t k = 0; k < gj_eta.size() && closest; ++k)
                        if (k != static_cast<size_t>(g) && deltaR2(sg_eta[s], sg_phi[s], gj_eta[k], gj_phi[k]) < d2)
                            closest = false;
                    if (closest)
                        subjets.emplace_back(d2, s);
                }
                std::sort(subjets.begin(), subjets.end());
                if (subjets.size() > 2)
                    subjets.resize(2);
                LorentzVectorM sd;
                for (const auto& [d2, s] : subjets)
                    sd += LorentzVectorM(sg_pt[s], sg_eta[s], sg_phi[s], sg_mass[s]);
                if (!subjets.empty() && std::isfinite(sd.mass()) && sd.mass() > min_ref_mass)
                    refs[j] = {sd.mass(), RefType::GenJet};
            }
            return refs;
        }

        // Relative core resolution of the regressed mass for a jet of this pt and reference type.
        inline double resolution(double pt,
                                 RefType type,
                                 const std::vector<double>& pt_edges,
                                 const std::vector<double>& sigma_resonant,
                                 const std::vector<double>& sigma_genjet) {
            const auto& sigma = type == RefType::Resonant ? sigma_resonant : sigma_genjet;
            size_t bin = 0;
            while (bin + 1 < sigma.size() && bin + 1 < pt_edges.size() && pt >= pt_edges[bin + 1])
                ++bin;
            return sigma[bin];
        }

        // Hybrid JMR variation (scale = +1 up, -1 down) of the fat-jet masses.
        template <typename IdxVec, typename GenIdxVec>
        RVecLV smearMassHybrid(const RVecLV& p4,
                               const RVecF& massCorr,
                               int scale,
                               double jmr,
                               const std::vector<double>& pt_edges,
                               const std::vector<double>& sigma_resonant,
                               const std::vector<double>& sigma_genjet,
                               double min_ref_mass,
                               const GenIdxVec& genJetIdx,
                               const RVecI& gp_pdg,
                               const IdxVec& gp_mother,
                               const RVecF& gp_eta,
                               const RVecF& gp_phi,
                               const RVecF& gp_mass,
                               const RVecF& gj_eta,
                               const RVecF& gj_phi,
                               const RVecF& sg_pt,
                               const RVecF& sg_eta,
                               const RVecF& sg_phi,
                               const RVecF& sg_mass,
                               uint32_t run,
                               uint32_t lumi,
                               uint64_t event) {
            const auto refs = referenceMasses(p4,
                                              genJetIdx,
                                              gp_pdg,
                                              gp_mother,
                                              gp_eta,
                                              gp_phi,
                                              gp_mass,
                                              gj_eta,
                                              gj_phi,
                                              sg_pt,
                                              sg_eta,
                                              sg_phi,
                                              sg_mass,
                                              min_ref_mass);
            RVecLV out(p4.size());
            for (size_t i = 0; i < p4.size(); ++i) {
                double factor = 1.;
                const double m = p4[i].mass() * (i < massCorr.size() ? massCorr[i] : 0.f);
                if (m > 0.) {
                    const Reference& ref = refs[i];
                    bool matched = false;
                    if (ref.type != RefType::None) {
                        const double sigma = resolution(p4[i].pt(), ref.type, pt_edges, sigma_resonant, sigma_genjet);
                        matched = std::abs(m - ref.mass) < 3. * sigma * ref.mass;
                        if (matched) {
                            const double sf_up = std::sqrt(1. + (jmr / sigma) * (jmr / sigma));
                            const double sf = scale > 0 ? sf_up : std::max(0., 2. - sf_up);
                            factor = 1. + (sf - 1.) * (1. - ref.mass / m);
                        }
                    }
                    // unmatched: sigma sqrt(sf_up^2 - 1) = jmr, independent of sigma
                    if (!matched && scale > 0)
                        factor = 1. + jmr * gaussian(run, lumi, event, i);
                }
                factor = std::max(0., factor);
                out[i] = LorentzVectorM(p4[i].pt(), p4[i].eta(), p4[i].phi(), p4[i].mass() * factor);
            }
            return out;
        }

    }  // namespace fatjet_mass

}  // namespace correction
