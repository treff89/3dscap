# Recurrence risk model: ABR, ABR + remplissage, Latarjet

Draft v0.1, 2026-11-29. Evidence: `recurrence.json` (120 records; every number has a verbatim abstract quote, checked automatically by `_work/build_records.py`). Coefficients: `recurrence-model.json`. Reference evaluator and calibration scenarios: `_work/evaluate.py`.

**Status.** This is a transparent set of literature-derived priors. It is not a model fitted to patient-level data, and it has not been validated. The page should say so. The one attempt to pool individual data from 14 ABR studies (n=5591) reached an AUC of only 0.54–0.57 (`vanspanning2025_ml`). Even the best scores have AUCs around 0.73–0.84 (Li DTD, H/G ratio, ISIS). Present the model's output as a range for counselling, not as a prediction for an individual patient.

---

## 1. Outcome and definitions

- **Modelled endpoint:** recurrent instability (dislocation **or** subluxation, as recorded by a clinician) at **mid-term follow-up (~2–5 y)**.
- The definition changes the numbers a lot:
  - MOON, 2 y: 8.7% dislocation, 24.9% patient-reported subluxation, 4.8% repeat surgery (`wolf2026_moon`).
  - Woodmass RCT: redislocation 22% vs "overall instability" 30% in the ABR arm (`woodmass2024_rct`).
  - Murphy, ≥10 y: recurrent instability 31.2%, dislocation 16.0%, revision 17.0% (`murphy2019_10y`).
- **Conversions offered by the page** (`outcome.conversions`). These are multiplied on the risk, not the odds:

| | Dislocation share of recurrent instability | Revision share |
|---|---|---|
| ABR | 0.55 (0.45–0.75) | 0.55 |
| ABR+R | 0.70 (0.5–0.8) | 0.45 |
| Latarjet | 0.45 (0.35–0.6) | 0.45 |

- The bone-loss definitions follow the sources:
  - GBL = % loss of the inferior glenoid width on an en-face best-fit circle (CT or MRI).
  - Glenoid track GT = 0.83·D − d.
  - **DTD = GT − HSI**. DTD < 0 means off-track. 0 ≤ DTD < 10 mm means near-track or peri-track. Yamamoto's "peripheral track" is defined as HSI/GT ≥ 0.75, and Li's near-track as DTD < 8 mm.

## 2. Model form

```
odds = baselineOdds(procedure) × Π OR(factor) × OR(horizon)
risk = odds / (1 + odds)        (display clamped to 1–95%)
```

The model works on the **odds scale** because:
- most sources report ORs;
- multiplying risks directly would exceed 100% when several factors stack.

When the baseline is low, OR ≈ RR. The RRs from Verweij and Goodrich were therefore used as approximate ORs.

**Reference patient (all ORs = 1):**
- age 20–29, male, primary surgery;
- 2–5 pre-op episodes, ≤6 months from first dislocation;
- GBL 0%, on-track with DTD ≥10 mm, small or no Hill-Sachs;
- no hyperlaxity, recreational or no sport, non-contact.

## 3. Arthroscopic Bankart repair (ABR)

**Baseline: 7% (range 4–11%), evidence tier B.** Source populations:
- no-GBL group 6.3% at 5 y (Dekker 2020, n=405, mean age 27.5);
- on-track 8% (Shaha 2016, military);
- redislocation 6.3% when older than 22 (Porcellini 2009, n=385);
- ISIS <4: 4% (Phadnis) and 6.3% pooled (Rosenberg).

With typical case-mix multipliers this baseline reproduces the population-average ABR recurrence of about 13–17%:
- Sánchez Cruz 2026 MA: 13.3%, n=11,038;
- Zhang 2022: 15.3%;
- van Spanning 2025 IPD: 15.4%;
- Kennedy 2019 trim-and-fill: 17.4%.

| Factor | Level | OR (range) | Tier | Basis (key numbers) |
|---|---|---|---|---|
| Age | <16 | 4.0 (2–8) | C | Torrance: RR 2.2 for <16 vs ≥16 in adolescent rugby; recurrence 93% (<16), 51% (all <18). Paediatric SRs: 24–28% |
| | 16–19 | 1.8 (1.2–3.0) | B | <20 vs ≥20: OR 2.14 (Sánchez Cruz), RR 2.02 (Verweij), 27.0% vs 13.3% (Bulleit, OR≈2.4), HR 2.4 for dislocation (Ontario, n=5904). Rescaled against 20–29 rather than all ≥20 |
| | 30–39 | 0.6 (0.4–0.9) | B | Verweij RR 2.62 for ≤30 vs >30; Kennedy meta-regression (negative association with age) |
| | ≥40 | 0.5 (0.3–0.9) | D | Extrapolated |
| Sex | female | 0.8 (0.65–1.05) | C | Male RR 1.25 (Goodrich); OR 1.6 (Zhang); null in Nguyen (OR 1.05) and Verweij. Partly mediated by bone loss and laxity (MOON, Magnuson) |
| Glenoid bone loss | per 1% | 1.08 (1.05–1.12); 1.10 if track unknown | B | Back-calculated: Dekker any-GBL OR 4.21 over mean 15% → 1.10/%; Shaha 2015 Q4 (27.8%) vs Q1–3 (7.3%) → ≈1.11/%; Dadoo revision 1.19/%; Yian GBL ≥10% adjusted OR 7.47 |
| Track | off-track (DTD<0) | 4.5 (2.2–8.7) | B | OR 4.35 (Sánchez Cruz), 5.53 (Zhang), RR 3.24 (Verweij), 8.3 (Locher, revision), adjusted 2.86 (Yian); Shaha 2016: 75% vs 8% |
| | near-track (0–10 mm) | log-linear, from 1.0 at 10 mm to 3.0 (1–5) at 0 mm | C | Barrow: "increased exponentially" below 10 mm; Li: 8 mm cut-off, AUC 0.73; Lin high-risk contact + DTD<10 mm: 66.7% (n=9). **Null** in the Dutch military cohort (AUC 0.49) and Dadoo (P=.59). Mostly one institution |
| Hill-Sachs on AP-ER radiograph | only if track unknown | 2.6 (1.7–4.2) | B | OR 2.63 (Sánchez Cruz), 3.61 (Zhang), RR 1.77 (Verweij) |
| Large Hill-Sachs (≥20 mm wide or ≥15% of head diameter) | added to track | 1.3 (1.0–2.0) | D | MacDonald post hoc; Kim 2024: length OR 1.38/mm within peripheral-track lesions; Honoki: LEA >90° 36.7% vs 17.6% |
| Pre-op episodes | 1 (first-time) | 0.5 (0.3–0.8) | B | Abdel Khalik: cumulative instability OR 0.32 vs recurrent; Do 2025: 13.8% vs 24.2% at 13.8 y; Verweij >1: RR 2.02 |
| | >5 | 1.3 (1.0–2.1) | C | >5 not significant (Zhang, Verweij); Ontario ≥3: HR 2.1 for revision |
| Time first dislocation → surgery | >6 months | 1.5 (1.0–2.9) | C | Verweij RR 2.86; Dekker >5 months independent; Porcellini. Shrunk because it is collinear with episode count. Not applied when episodes = 1 |
| Sport type | overhead | 1.2 (1.0–1.8) | D | ISIS item; not confirmed by meta-analysis |
| | contact | 1.6 (1.1–2.8) | B | OR 1.65 (Sánchez Cruz), 1.54 (Zhang) |
| | collision | 2.2 (1.3–3.5) | C | Saleet 17% vs 8% (contact vs non-contact); rugby 33% (Nakagawa); collision athletes >12.3% failure at any DTD (Barrow) |
| Sport level | competitive | 1.8 (1.1–2.7) | B | OR 2.73 (Sánchez Cruz), RR 2.40 (Verweij). Shrunk because it overlaps with contact status |
| Hyperlaxity | yes | 1.8 (1.0–4.5) | C | Inconsistent: OR 4.55 (Zhang) vs 1.76, NS (Sánchez Cruz) vs not confirmed (Verweij). Boden: worse in near-track shoulders |
| Revision surgery | yes | 2.5 (1.5–5.0) | D | Revision ABR recurrence 17.1% (Baur), 14.4% (Lho), 14.7% (Friedman), 43% (Elamo). No adjusted comparison with primary ABR exists |

The model does not include smoking (Verweij 2023: OR 3.9; MOON), psychological score (PAS-22, MOON), ALPSA lesion (RR 1.90), or anchor number/technique. None of these are page inputs.

## 4. ABR + remplissage (ABR+R)

ABR+R is derived from ABR. Its risk is ABR odds (all factors) × a **remplissage effect that depends on track status** × an extra GBL term. It requires a Hill-Sachs lesion.

| Component | OR (range) | Tier | Basis |
|---|---|---|---|
| Remplissage effect, off-track or engaging | 0.20 (0.10–0.35) | A | RCT (MacDonald/Woodmass, n=102, GBL<15%): dislocation 18% vs 4% at 2 y (OR≈0.19); 22% vs 8% redislocation and 30% vs 10% overall instability at ~4 y (OR 0.26–0.31). MAs: OR 0.11 (Pawłuś), 4.22 for isolated ABR (Villarreal-Espinosa), 16.8% vs 3.2% (Hurley 2020) |
| Remplissage effect, near-track | 0.25 (0.10–0.5) | C | Lin 2023 high-risk: 4.2% vs 66.7%; PIT: remplissage = −8 points |
| Remplissage effect, central on-track | 0.40 (0.25–1.0) | C | On-track MAs: RR 0.28 (Guthrie), RR 3.39 for ABR alone (Kahlon). Very low certainty. RCT subgroup with LEA <90°: no benefit (17.6% vs 15.0%) |
| Extra GBL slope above 10% | 1.05/% (1.0–1.12) | C | Cavalier: glenoid erosion >10%, OR 35 (CI 8–149); Yang 2018: GBL >15%, ABR+R 28.6% vs Latarjet 6.1%; Gouveia: soft-tissue repair fails more at 10–15% GBL |

Notes:
- Collision, competitive and revision status carry over from ABR unchanged. This is consistent with Yang 2018: the adjusted odds of recurrence for ABR+R relative to Latarjet were 3.56 in revision patients and 2.37 in collision/contact athletes.
- Long-term ABR+R recurrence (≥5 y): 10% (Tansey SR), 15.6% (Brejuin), 9.3% (Martinez-Catalan), 4.5% (Ben-Ari, off-track, GBL <13.5%, military, n=22).

## 5. Latarjet

**Baseline: 4% (range 2–7%), tier B.**
- primary Latarjet: 5.1% (Bulleit 2025 MA);
- total recurrent instability, open vs arthroscopic: 2.0% vs 2.4% (Hurley 2019);
- redislocation: 2.7% (Rollick);
- 4.2% (Manea MA);
- 6% at 5 y (Billaud);
- RCT redislocation: 2% (Kukkonen 2022).

**Open vs arthroscopic.** The arthroscopic multiplier is 1.1 (0.8–1.5), tier B:
- recurrence is no different (Hurley 2019; Deng 2023);
- all-cause revision is higher after arthroscopic Latarjet (Deng: OR 0.39 for open vs arthroscopic);
- there is a learning curve.

| Factor | OR (range) | Tier | Basis |
|---|---|---|---|
| Revision (prior stabilisation) | 3.0 (1.0–4.0) | B | 17.5% vs 5.1% (Bulleit 2025, crude OR≈3.9); subluxation 12.0% vs 3.3% (Jackson); no difference in Jegatheesan |
| Age <20 | 1.4 (1.0–2.5) | C | Bessière: <20 a risk in both arms. But adolescent Latarjet failure was 6% at 12 y (Waltenspül, vs 57% for ABR), and redislocation 4.8% in 17–20 y collision athletes (Hurley 2024) |
| Contact / collision | 1.2 / 1.3 (1.0–2.0) | D | Privitera: dislocation 8%, perceived instability 14%. Hurley 2021: 1.8% in collision athletes (ABR 14.5%). Yang 2018: 0% (ABR+R 30%) |
| Hyperlaxity | 1.0 (0.5–2.0) | C | Sahu: 12% vs 11%, OR 1.1 (0.32–3.45) |
| GBL >25%, per % above 25 | 1.05 (1.0–1.1) | D | GBL had no effect across the <5%, 5–15% and >15% groups (Billaud). The slope above 25% is an assumption |
| Predicted persistent off-track (DTD ≤ −7.45 mm) | 4.0 (1.5–10) | C | Calvo: subluxation 33% vs 2.2% (3 events); Bulleit: one study reported 4-fold risk with an engaging HSL |

The model does not include epilepsy (16.7% vs 2.5%), coracoid width, or graft position. It applies no multiplier for sex, episode count or time to surgery, because no Latarjet data exist for these.

## 6. Time horizon

These multipliers apply to the odds when "long-term (≥10 y)" is selected:

| Procedure | OR (range) | Tier | Basis |
|---|---|---|---|
| ABR | 2.0 (1.5–2.7) | B | Murphy 31.2% at ≥10 y vs a mid-term pooled ~15–17%; Zimmermann: 20% of first recurrences after 91 months; Imam: RR 3.00 at 6–10 y; Kennedy: recurrence rises with follow-up; Do 2025: 20.9% at 13.8 y in bone-loss-selected patients |
| ABR+R | 1.6 (1.2–2.5) | D | Tansey 10% at ~9 y vs MA 3–4% at mid-term |
| Latarjet | 1.4 (1.0–2.0) | C | Davey 7.7% at 22.7 y (dislocation 3.4%); Mizuno 5.9% at 20 y; recurrences cluster early (Zimmermann) |

## 7. Scores (displayed, not multiplied)

The page computes these from the same inputs. They are shown as cross-checks only: each score item is already a model factor, so multiplying them in would double-count.

**ISIS (Balg & Boileau 2007)**
- Points: age ≤20 = 2, competitive sport = 2, contact or forced-overhead sport = 1, hyperlaxity = 1, Hill-Sachs on AP in ER = 2, loss of the inferior glenoid contour = 2 (verbatim table: `isis_points_table`).
- Observed ABR recurrence by score:
  - ISIS <4: 4–6.3%;
  - ISIS ≥4: 26% pooled (70% in Phadnis);
  - ISIS >6: 70% in the derivation cohort (n=131, tested on the same patients), RR 4.88 (Verweij).
- In older, lower-risk cohorts ISIS ≤6 discriminates poorly (Ruiz Ibán: 12.8% vs 20%, NS).

**GTIMS (Di Giacomo 2020)**
- This is the score the brief calls "GLIS". No paper uses the acronym "GLIS"; the published name is the Glenoid Track Instability Management Score.
- It replaces ISIS's two radiographic items with off-track on 3D-CT = 4 points. A score ≥4 → Latarjet.
- Allocation in the original paper: 14.3% Latarjet under GTIMS vs 69.4% under ISIS.
- The abstract gives no recurrence rates by score. Stefaniak 2024: GTIMS missed the on-track failures (15% of 45 failures were on-track).

**Di Giacomo 2014 paradigm**
- Glenoid grafting at ≥25% GBL (verbatim).
- The four-cell table (on/off-track × GBL <25%/≥25%) is in the full text only and was not verified verbatim here.

**Pittsburgh Instability Tool (Charles 2025)**
- The closest existing analogue to this model: on-track shoulders only, GBL ≤20%, remplissage = −8 points.
- Recurrence from 2.2% (low-risk group) to 51.3% (extreme-risk group).
- The point weights are in the full text only. Suggest checking them against our ORs.

## 8. Presenting uncertainty

- **Monte Carlo (4000 draws):**
  - baseline: logit ~ N(logit(point), (logit(hi) − logit(lo))/3.29);
  - each factor: ln OR ~ N(ln(point), (ln(hi) − ln(lo))/3.29), treating each lo–hi range as an approximately 90% interval.
- **Show** the point estimate together with the 10th–90th percentile interval (80%), not just one number.
- **Show evidence tiers:** a per-factor contribution bar (log-OR) coloured by tier A, B, C or D. Hatch or flag tier-D contributions.
- **Flags:** show the warnings in `flags` whenever an input is outside the evidence. Examples: ABR with GBL >20% (most cohorts excluded these), off-track ABR, ABR+R with GBL >15%, Latarjet with predicted persistent off-track, age <16.
- **Outcome toggle:** show either recurrent instability or dislocation only, using the conversions in §1. Always state the outcome definition next to the number.
- **Stacking caveat:** the model assumes factors are independent. With 5 or more risk factors, absolute risk is probably overestimated (ISIS 8–10-like scenario: model 85% vs ~70% observed for ISIS >6). With 0–1 factors the model matches cohorts well.

## 9. Calibration check (point estimate, with 80% interval)

Output of `_work/evaluate.py` against published subgroups. "mid" = ~2–5 y; "long" = ≥10 y.

| Scenario | Horizon | ABR | ABR+R | Latarjet | Published |
|---|---|---|---|---|---|
| Reference (25 y M, 2–5 episodes, GBL 0, DTD 15, recreational, non-contact) | mid | 7% (5–10) | n/a | 4% (2–6) | ABR 6.3% (Dekker no-GBL), 8% (Shaha on-track) |
| Typical ABR candidate (24 y, GBL 8%, DTD 14, contact) | mid | 18% (11–29) | 8% (4–16) | 5% (3–8) | pooled ABR 13–17% |
| Kukkonen-like (21 y M, GBL 8%, DTD 12, contact) | mid | 18% (11–29) | 8% | 5% (3–8) | RCT redislocation ABR 21% vs Latarjet 2%. **Model under-predicts ABR in this RCT** |
| Off-track (25 y, GBL 15%, DTD −3) | mid | 52% (33–70) | 22% (9–41) | 4% (2–6) | Shaha 2016 off-track ABR 75% (6/8) |
| Adolescent rugby <16 (competitive collision, HS on x-ray) | mid | 83% (67–93) | 67% | 7% (4–13) | Torrance <16: 93% |
| Woodmass-RCT-like (27 y, off-track, GBL 7%, large HS) | mid | 43% (26–61) | 13% (6–27) | 4% | RCT 30% vs 10% (overall instability) |
| Lin high-risk (18 y, contact competitive, DTD 5) | mid | 52% (32–71) | 21% (9–44) | 7% | 66.7% (6/9) vs 4.2% (1/24). **ABR+R over-predicted** |
| Off-track + GBL 18% (28 y) | mid | 58% | 29% (12–53) | 4% (2–6) | Yang 2018: ABR+R 28.6% vs Latarjet 6.1% |
| Adolescent 16 y, contact | long | 45% (28–62) | 20% | 9% (5–17) | Waltenspül 12 y: ABR 57% vs Latarjet 6% |
| Low-risk 35 y F (GBL 3%, DTD 18) | mid | 4% (3–7) | n/a | 4% | ISIS 0–3: 4–6.3% |
| ISIS 8–10-like (19 y, competitive contact, lax, HS, GBL 12%) | mid | 85% (67–94) | 72% | 7% | ISIS >6: 70%. **Over-predicted (stacking)** |
| Revision (24 y, GBL 12%, DTD 6, contact, >5 episodes) | mid | 60% (39–79) | 30% | 13% (6–24) | revision ABR series 14–17% (selected, low bone loss); revision Latarjet 10–17.5% |

The model reproduces the direction and rough size of procedure contrasts in most scenarios:
- ABR/Latarjet ratio near 1.75 in low-risk patients, rising to over 10 in high-risk patients;
- this matches Masud's NMA, where outcomes were similar across procedures at GBL 0–10% and Latarjet was superior at 10–20%;
- and the pooled ABR vs Latarjet RR of about 2.9–3.1 (Imam, Lui).

## 10. Gaps and caveats for the surgeon user

1. **Comparative trials.**
   - Only one ABR vs Latarjet RCT reports recurrence (Kukkonen 2022, young Finnish males, 21% vs 2% redislocation at 2 y). Its 5-year paper (BJSM 2026, PMID 42869625) has no PubMed abstract and the publisher page was blocked, so its numbers are **not** extracted. Add them by hand.
   - **No published RCT of ABR+R vs Latarjet** was found. STABLE (NCT05705479, GBL 10–20%, n=114) is ongoing.
   - The "Moroder RCT" compares Latarjet with an iliac-crest J-bone graft (1/30 Latarjet subluxation at 2 y; 1 recurrence at 5 y), not with a soft-tissue repair.
   - No Hurley-led RCT was found. Hurley's work consists of SR/MAs and matched cohorts.
2. **Registries.**
   - Norway: 10% patient-reported recurrence at 1 y after ABR, with 54% register completeness (Blomquist 2012). No later recurrence report from the Norwegian register was found.
   - Ontario population cohort (Wasserstein 2013, n=5904; probably the "Leroux" in the brief): dislocation 6.9%; age <20 HR 2.4–2.7; ≥3 pre-op dislocations HR 10.6 for dislocation (either shoulder).
   - US PearlDiver and TriNetX claims data are confounded by indication.
   - **No Danish, New Zealand or "JOINTS" recurrence registry publications were found on PubMed.** Treat these as unverified.
3. **DTD/near-track:** strong in Pittsburgh cohorts (Barrow, Li, Lin, Boden and Charles overlap) but not reproduced in Dutch military patients or at 10 y (Dadoo). Hence tier C.
4. **Subcritical bone loss:** the 13.5% threshold (Shaha 2015) is a **WOSI** threshold. Its recurrence evidence is the 3/3 failures in football players (Dickens 2017). The model uses a continuous GBL slope instead of a step at 13.5%.
5. **Hyperlaxity, sex, overhead sport and time to surgery** have inconsistent or weak evidence. Keep their weights small and flag them.
6. **Abstract typos:**
   - Zhang 2022: age CI printed as "2.8–96.23";
   - Torrance 2018: RR CI printed as "1.2–2.1", which excludes the point estimate 2.2;
   - Bessière 2013: "P=012".
7. **No individual-patient validation exists.** A local audit (if the user's unit has data) would be the right way to recalibrate the baselines.
