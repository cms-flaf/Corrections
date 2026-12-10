from .CorrectionsCore import *


class FatJetMassProducer:
    """AK8 jet mass scale (JMS) and resolution (JMR) variations, MC only.

    JMAR recommendation for DNN-regressed masses: no central correction, uncertainties of 2%
    (JMS) and 3% (JMR); see fatjet_mass.h for the references and the method. Each source
    shifts only the mass of FatJet_p4, starting from the Central correction (JEC + JER) when
    it is there. Every other object keeps its Central p4 in these trees, and so does MET,
    which does not take FatJet deltas.

    JMS: m x (1 +- jms).
    JMR: hybrid method as for JER, on the regressed mass with the regression target (gen
    top/H/W/Z mass or gen soft-drop mass) as the true mass. Matched jets (within 3 sigma) are
    scaled, m' = m_ref + sf (m - m_ref), with sf_up = sqrt(1 + (jmr/sigma)^2) and
    sf_down = 2 - sf_up; unmatched jets get m x (1 + jmr x N(0, 1)) up and nominal down. The
    Gaussian number is fixed by (run, lumi, event, jet index).

    Configuration (corrections.fatjet_mass): jms, jmr (relative, defaults 0.02 and 0.03), the
    source names (jms_source, jmr_source, defaults JMS and JMR), and the relative core
    resolution of the regressed mass in pt bins: resolution.pt_edges (lower edges),
    resolution.resonant (top/H/W/Z reference) and resolution.genjet (gen soft-drop
    reference), resolution.min_ref_mass (GeV, gen soft-drop masses below are not used).
    """

    def __init__(self, config=None):
        config = config or {}
        self.jms = float(config.get("jms", 0.02))
        self.jmr = float(config.get("jmr", 0.03))
        self.jms_source = config.get("jms_source", "JMS")
        self.jmr_source = config.get("jmr_source", "JMR")
        res = config.get("resolution", {})
        self.pt_edges = [float(x) for x in res.get("pt_edges", [0.0])]
        self.sigma_resonant = [float(x) for x in res.get("resonant", [0.10])]
        self.sigma_genjet = [float(x) for x in res.get("genjet", [0.10])]
        self.min_ref_mass = float(res.get("min_ref_mass", 10.0))
        if not (
            len(self.pt_edges) == len(self.sigma_resonant) == len(self.sigma_genjet)
        ) or any(s <= 0 for s in self.sigma_resonant + self.sigma_genjet):
            raise RuntimeError(
                "fatjet_mass: resolution.pt_edges, resonant and genjet must have the same"
                f" length and positive widths, got {res}"
            )
        if self.jms <= 0 or self.jmr <= 0:
            raise RuntimeError(
                f"fatjet_mass: jms and jmr must be positive, got {self.jms}, {self.jmr}"
            )
        declareProviderHeader("fatjet_mass.h")

    def getP4Variations(self, df, source_dict):
        columns = set(df.GetColumnNames())
        base = (
            f"FatJet_p4_{central}"
            if f"FatJet_p4_{central}" in columns
            else "FatJet_p4_nano"
        )
        ns = "::correction::fatjet_mass"

        def vec(values):
            return "std::vector<double>{" + ", ".join(repr(v) for v in values) + "}"

        def jmr(scale):
            return (
                f"{ns}::smearMassHybrid({base}, FatJet_particleNet_massCorr, {scale},"
                f" {self.jmr!r}, {vec(self.pt_edges)}, {vec(self.sigma_resonant)},"
                f" {vec(self.sigma_genjet)}, {self.min_ref_mass!r}, FatJet_genJetAK8Idx,"
                " GenPart_pdgId, GenPart_genPartIdxMother, GenPart_eta, GenPart_phi,"
                " GenPart_mass, GenJetAK8_eta, GenJetAK8_phi, SubGenJetAK8_pt,"
                " SubGenJetAK8_eta, SubGenJetAK8_phi, SubGenJetAK8_mass, run,"
                " luminosityBlock, event)"
            )

        shifted = {
            (self.jms_source, up): f"{ns}::scaleMass({base}, {1 + self.jms!r})",
            (self.jms_source, down): f"{ns}::scaleMass({base}, {1 - self.jms!r})",
            (self.jmr_source, up): jmr(+1),
            (self.jmr_source, down): jmr(-1),
        }
        for source in [self.jms_source, self.jmr_source]:
            updateSourceDict(source_dict, source, "FatJet")
            for scale in getScales(source):
                syst_name = getSystName(source, scale)
                df = df.Define(f"FatJet_p4_{syst_name}", shifted[(source, scale)])
                df = df.Define(
                    f"FatJet_p4_{syst_name}_delta",
                    f"FatJet_p4_{syst_name} - FatJet_p4_{nano}",
                )
        return df, source_dict
