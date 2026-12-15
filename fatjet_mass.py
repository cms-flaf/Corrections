import math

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
    reference), resolution.min_ref_mass (GeV: resonances and gen soft-drop masses at or below
    it are not used as references).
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
        self._validate(res)
        declareProviderHeader("fatjet_mass.h")

    def _validate(self, res):
        def fail(what):
            raise RuntimeError(f"fatjet_mass: {what}")

        finite = math.isfinite
        if not (finite(self.jms) and 0 < self.jms < 1):
            fail(f"jms must be finite and in (0, 1), got {self.jms}")
        if not (finite(self.jmr) and self.jmr > 0):
            fail(f"jmr must be finite and positive, got {self.jmr}")
        if self.jms_source == self.jmr_source:
            fail(f"jms_source and jmr_source must differ, both are {self.jms_source}")
        n = len(self.pt_edges)
        if n == 0 or n != len(self.sigma_resonant) or n != len(self.sigma_genjet):
            fail(
                "resolution.pt_edges, resonant and genjet must be non-empty and of the"
                f" same length, got {res}"
            )
        if not all(finite(x) for x in self.pt_edges) or any(
            b <= a for a, b in zip(self.pt_edges, self.pt_edges[1:])
        ):
            fail(
                f"resolution.pt_edges must be finite and strictly increasing, got {res}"
            )
        if not all(
            finite(x) and x > 0 for x in self.sigma_resonant + self.sigma_genjet
        ):
            fail(f"resolution widths must be finite and positive, got {res}")
        if not (finite(self.min_ref_mass) and self.min_ref_mass >= 0):
            fail(
                f"resolution.min_ref_mass must be finite and >= 0, got {self.min_ref_mass}"
            )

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
