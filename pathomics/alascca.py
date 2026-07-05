"""Convert model probabilities into a structured ALASCCA eligibility report.

The model emits five binary probabilities (PIK3CA, PIK3R1, PTEN, KRAS,
BRAF V600E) plus a 3-way ALASCCA group probability. This module turns
that into a clinical-decision-style output:

  ALASCCA group A   → hotspot PIK3CA suspected → confirm by NGS,
                      then 160 mg aspirin × 3 yr.
  ALASCCA group B   → non-hotspot PI3K-pathway alteration suspected →
                      confirm by NGS, then 160 mg aspirin × 3 yr.
  Not eligible      → no PI3K alteration suspected → standard care;
                      NGS still recommended if other clinical drivers.

Group A precedence is enforced. Decision thresholds are conservative —
we'd rather over-refer for NGS than under-refer.

This module performs no inference and no IO; it is a pure transform from
probabilities → human-readable decision.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Iterable


# ---------------------------------------------------------------------------
# Thresholds (tunable)
# ---------------------------------------------------------------------------

@dataclass
class DecisionThresholds:
    # Strong PIK3CA signal → almost certainly Group A or B; don't miss it.
    pik3ca_screen: float = 0.30          # gate to "elevated PI3K suspicion"
    # Group A specifically (3-way head, class index 1).
    group_a_call: float = 0.40
    # Group B specifically (3-way head, class index 2). PIK3R1/PTEN are sparse,
    # so this also fires on strong individual gene heads.
    group_b_call: float = 0.40
    pik3r1_call: float = 0.50
    pten_call: float = 0.50
    # Below this on every group-related signal → "not eligible".
    null_ceiling: float = 0.20


# ---------------------------------------------------------------------------
# Output report
# ---------------------------------------------------------------------------

@dataclass
class ALASCCAReport:
    patient_id: str
    predicted_group: str            # "A", "B", "not_eligible", "indeterminate"
    confidence: float               # in [0, 1] — the head's max prob for the call
    rationale: list[str] = field(default_factory=list)
    head_probabilities: dict[str, float] = field(default_factory=dict)
    group_probabilities: dict[str, float] = field(default_factory=dict)
    confirmatory_ngs_recommended: bool = True
    suggested_regimen: str = "Aspirin 160 mg PO daily × 3 years (per ALASCCA)"
    aspirin_eligible_pending_ngs: bool = False

    def as_dict(self) -> dict:
        return asdict(self)

    def as_text(self) -> str:
        lines = [
            f"PATIENT:        {self.patient_id}",
            f"PREDICTED:      ALASCCA Group {self.predicted_group}",
            f"CONFIDENCE:     {self.confidence:.2f}",
            f"GROUP PROBS:    " + ", ".join(
                f"{k}={v:.2f}" for k, v in self.group_probabilities.items()
            ),
            f"GENE PROBS:     " + ", ".join(
                f"{k}={v:.2f}" for k, v in self.head_probabilities.items()
            ),
            "RATIONALE:",
        ]
        lines.extend(f"  • {r}" for r in self.rationale)
        if self.aspirin_eligible_pending_ngs:
            lines.append(f"REGIMEN (pending NGS confirmation): {self.suggested_regimen}")
        else:
            lines.append("REGIMEN: not indicated by H&E pathomics screen.")
        if self.confirmatory_ngs_recommended:
            lines.append("NEXT STEP: confirmatory NGS panel covering PIK3CA / PIK3R1 / PTEN.")
        return "\n".join(lines)


# ---------------------------------------------------------------------------
# Decision logic
# ---------------------------------------------------------------------------

# Order matters: GROUP_TO_INDEX = {"WT":0, "A":1, "B":2}
_GROUP_INDEX = {"WT": 0, "A": 1, "B": 2}


def build_alascca_report(
    patient_id: str,
    head_probs: dict[str, float],            # keys: pik3ca, pik3r1, pten, kras, braf_v600e
    group_probs: Iterable[float] | dict[str, float],   # 3 values for {WT, A, B}
    thresholds: DecisionThresholds | None = None,
) -> ALASCCAReport:
    """Build a structured ALASCCA decision from one patient's head outputs.

    Group A precedence:
        If group_A prob ≥ threshold OR (PIK3CA prob is very high), call A.
        Else if group_B prob ≥ threshold OR (PIK3R1/PTEN strongly positive), call B.
        Else if all signals below null_ceiling, call not_eligible.
        Else indeterminate.
    """
    th = thresholds or DecisionThresholds()

    # Normalise group_probs -> dict.
    if isinstance(group_probs, dict):
        gp = {k: float(v) for k, v in group_probs.items()}
    else:
        gp_list = list(group_probs)
        if len(gp_list) != 3:
            raise ValueError("group_probs must have 3 elements: [WT, A, B]")
        gp = {"WT": float(gp_list[0]), "A": float(gp_list[1]), "B": float(gp_list[2])}

    hp = {k: float(v) for k, v in head_probs.items()}
    rationale: list[str] = []

    # -- Group A path (precedence) --
    a_signal = max(gp.get("A", 0.0), 0.0)
    pik3ca_signal = hp.get("pik3ca", 0.0)

    if a_signal >= th.group_a_call:
        rationale.append(
            f"3-way ALASCCA head probability for Group A is {a_signal:.2f} "
            f"(≥ threshold {th.group_a_call}). Suggests PIK3CA hotspot mutation."
        )
        if pik3ca_signal >= th.pik3ca_screen:
            rationale.append(
                f"PIK3CA-any head probability {pik3ca_signal:.2f} corroborates."
            )
        return ALASCCAReport(
            patient_id=patient_id,
            predicted_group="A",
            confidence=a_signal,
            rationale=rationale,
            head_probabilities=hp,
            group_probabilities=gp,
            aspirin_eligible_pending_ngs=True,
        )

    # If the PIK3CA-any signal is very strong but the group head can't decide
    # between A and B, still flag A as the safer call (hotspots dominate
    # PIK3CA-positive cases at population level).
    if pik3ca_signal >= 0.7 and gp.get("A", 0.0) > gp.get("B", 0.0):
        rationale.append(
            f"PIK3CA-any probability {pik3ca_signal:.2f} is very high and the "
            f"group head leans A over B ({gp.get('A',0.0):.2f} vs "
            f"{gp.get('B',0.0):.2f}). Calling A pending NGS."
        )
        return ALASCCAReport(
            patient_id=patient_id,
            predicted_group="A",
            confidence=pik3ca_signal,
            rationale=rationale,
            head_probabilities=hp,
            group_probabilities=gp,
            aspirin_eligible_pending_ngs=True,
        )

    # -- Group B path --
    b_signal = max(gp.get("B", 0.0), 0.0)
    pik3r1_signal = hp.get("pik3r1", 0.0)
    pten_signal = hp.get("pten", 0.0)

    if (b_signal >= th.group_b_call
            or pik3r1_signal >= th.pik3r1_call
            or pten_signal >= th.pten_call):
        if b_signal >= th.group_b_call:
            rationale.append(
                f"3-way ALASCCA head probability for Group B is {b_signal:.2f} "
                f"(≥ threshold {th.group_b_call})."
            )
        if pik3r1_signal >= th.pik3r1_call:
            rationale.append(
                f"PIK3R1 head probability {pik3r1_signal:.2f} ≥ threshold "
                f"{th.pik3r1_call}: deleterious PIK3R1 alteration suspected."
            )
        if pten_signal >= th.pten_call:
            rationale.append(
                f"PTEN head probability {pten_signal:.2f} ≥ threshold "
                f"{th.pten_call}: PTEN loss suspected."
            )
        if pik3ca_signal >= th.pik3ca_screen:
            rationale.append(
                f"Non-hotspot PIK3CA also possible (PIK3CA prob {pik3ca_signal:.2f})."
            )
        return ALASCCAReport(
            patient_id=patient_id,
            predicted_group="B",
            confidence=max(b_signal, pik3r1_signal, pten_signal),
            rationale=rationale,
            head_probabilities=hp,
            group_probabilities=gp,
            aspirin_eligible_pending_ngs=True,
        )

    # -- Not-eligible path --
    all_low = (
        gp.get("A", 0.0) < th.null_ceiling
        and gp.get("B", 0.0) < th.null_ceiling
        and pik3ca_signal < th.null_ceiling
        and pik3r1_signal < th.null_ceiling
        and pten_signal < th.null_ceiling
    )
    if all_low:
        rationale.append(
            "All PI3K-pathway signals below null ceiling "
            f"({th.null_ceiling}); no aspirin indication from H&E screen."
        )
        return ALASCCAReport(
            patient_id=patient_id,
            predicted_group="not_eligible",
            confidence=1.0 - max(gp.get("A", 0.0), gp.get("B", 0.0)),
            rationale=rationale,
            head_probabilities=hp,
            group_probabilities=gp,
            aspirin_eligible_pending_ngs=False,
            confirmatory_ngs_recommended=False,
        )

    # -- Indeterminate --
    rationale.append(
        "Signals are intermediate — no decision threshold reached. "
        "Recommend NGS regardless to resolve."
    )
    return ALASCCAReport(
        patient_id=patient_id,
        predicted_group="indeterminate",
        confidence=max(gp.get("A", 0.0), gp.get("B", 0.0), pik3ca_signal,
                       pik3r1_signal, pten_signal),
        rationale=rationale,
        head_probabilities=hp,
        group_probabilities=gp,
        aspirin_eligible_pending_ngs=False,
    )
