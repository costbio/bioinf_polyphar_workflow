# Pre-registration amendment 1 — the multi-target (tail) arm

**Date:** 2026-12-03. Amends `preregistration.md`, which is unchanged and still governs
every arm it defines. This document adds one arm and does not alter, reinterpret or
withdraw any existing one.

## 1. Full disclosure of what was already seen

This amendment is written **after** the original analysis was run on **net1** and after
its output was inspected. Specifically, before writing this, we looked at:

- `08_stats/results.csv` for net1 — all eight arms, including the primary HCC arm
  (+0.042, p = 0.080), the negative-control arm (HCC drugs on the Cluster1/AD panel,
  +0.043, p = 0.077) and the contrast arm (−0.0028, p = 0.78).
- `08_stats/surface.csv` — the descriptive score × min-targets grid, and specifically
  cells in its stringent corner, where HCC drugs on the HCC panel showed 3–6× the
  control rate while HCC drugs on the AD panel showed none.
- `08_stats/per_drug.csv` — the per-drug table, in which the seven highest-ranked HCC
  drugs were capmatinib, regorafenib, tepotinib, lenvatinib, sorafenib, axitinib and
  cabozantinib (two MET inhibitors and five multi-kinase inhibitors), with no drug
  surviving BH FDR (best q = 0.194, three drugs at raw p < 0.05 against 1.6 expected).

**Nothing in this amendment may be reported as a confirmatory result on net1.** net1 is
the discovery set and is reported as such.

## 2. Why the existing primary test is not the right test for this claim

`preregistration.md`'s primary statistic is a stratified difference in **mean** M. A mean
over a drug set has low power against a **sparse alternative** — a few strongly
promiscuous molecules among many null ones. That is the alternative polypharmacology
actually predicts for drugs that were never designed for it: most approved HCC drugs
have no reason to be promiscuous, and the claim was never that the average one is.

The net1 output is consistent with exactly that shape: a group mean indistinguishable
from its negative control, over a per-drug table whose top is a coherent kinase-inhibitor
list. A mean-based test is close to blind to this; it is not evidence against it.

## 3. The added arm, specified in full

**Per-drug hit count.** Reusing the existing per-protein aggregation (the same
`protein -> max percentile over that protein's targets` map that M is built from):

    n_hits(d) = number of PROTEINS at which drug d reaches percentile >= HIT_PERCENTILE

**Per-drug indicator.**

    I(d) = 1 if n_hits(d) >= MIN_HITS, else 0

**Constants, fixed here and not tunable per panel:**

| constant | value | justification, fixed a priori |
|---|---|---|
| `HIT_PERCENTILE` | **0.95** | top 5 % at a protein, against every library ligand scored there. Conventional; not chosen from the net1 grid. |
| `MIN_HITS` | **2** | the minimum count that can mean "poly-" at all. One target is not polypharmacology. |

**Test.** The indicator is passed through the EXISTING `permutation_test` unchanged. A
stratified mean difference over a 0/1 variable is a stratified difference in
**proportions**, and the within-stratum label permutation already implemented is exactly
its null. No new test, no new null, no new multiplicity beyond the arms listed below.

    statistic = sum_s w_s * ( proportion of positives in s with I = 1
                              - proportion of matched controls in s with I = 1 )

with the same weights w_s = n_positive_s / n_positive as every other arm, so the controls
are again read at the positives' size composition.

**Arms added per panel** (family `tail`):

| arm | what it asks |
|---|---|
| `<set> multi-target on work` | do more of this drug set hit >= 2 proteins in the top 5 % than matched controls do |
| `<set> multi-target on control` | the same on the negative-control panel |
| `multi-target: work minus control` | paired within ligand, as the existing contrast arm is |

**Reporting.** Raw p for every tail arm. The tail family is Holm-corrected **within
itself**, as a family of two (the matched panel and the control panel) exactly mirroring
how the original primary family of two is corrected. It is NOT merged into the original
primary family, and it does not change any p already reported. Non-HCC sets get the same
count arm in the `exploratory` family, uncorrected, mirroring the existing pattern.

## 4. The other subtypes are NOT confirmatory

This is a correction to how the amendment was first conceived and it is load-bearing.

net2, net3 and Cluster1–4 are **different panels of different proteins**, selected from
different subtype gene sets. Subtype heterogeneity is the premise of the whole study. A
drug that is multi-target on net1 and not on net2 is a **result about those two
subtypes**, not a failed replication, and must never be reported as one.

So what pre-specification buys here is narrower than out-of-sample validation, and the
claim made for it is correspondingly narrow:

- **It does buy:** the statistic, its two constants and its reporting rule are fixed
  before any panel other than net1 is looked at, so they cannot be tuned per subtype to
  manufacture a result. Every panel is analysed with one fixed instrument.
- **It does not buy:** independent confirmation of a net1 hypothesis. There is no such
  claim in this document.

**What IS a confirmable prediction**, and is tested as one: within each panel, that the
set matched to that panel's disease shows the effect and the mismatched set does not
(the `work minus control` contrast). That contrast is pre-specified here for every panel.

## 5. What would falsify the added arm

A null tail arm on a panel means: on that panel, drugs of that set are no more likely to
reach the top 5 % at two or more proteins than size-matched approved drugs are. That is
reported plainly as a negative result for that panel, in the same words whether it is the
first panel or the last.

## 6. What this does not fix

The positive-control gate still applies unchanged. Every tail row carries the same
`interpretable` verdict as every other row, and on the current controls that verdict is
"no". This amendment adds a better-specified test; it does not make the scoring function
discriminate any better, and it is not an argument that the gate should be relaxed.
