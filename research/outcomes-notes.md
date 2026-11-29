# Anterior shoulder instability: outcome evidence notes

Built 2026-11-29 from PubMed E-utilities (abstracts) plus one PMC full text (Kukkonen 2022 RCT, PMC8899479).

- `outcomes.json` has 281 records from 102 PMIDs. Every `quote` was machine-checked as an exact substring of the cached abstract or full text (`scratch/tools/build.py`; 0 failures).
- `outcomes-summary.json` holds the best single estimate per procedure and domain. Each estimate cites record ids. Its certainty grade is my judgement: high, moderate or low.
- The pipeline can be rerun: `python3 -I scratch/tools/build.py && python3 -I scratch/tools/summary.py`. The cached abstracts are in `scratch/abs/`. Record ids are positional, so add any new records at the end of `build.py` to keep existing ids stable.

## Big-picture caveats (put these on the page)

1. **Confounding by indication.** Almost all comparisons are observational. Latarjet patients usually have more bone loss, more dislocations, more revision cases and more collision sport. Remplissage patients have a Hill-Sachs lesion by definition. Pooled single-arm rates should not be read as treatment effects.
2. **Only a few RCTs exist:**
   - ABR vs open Latarjet in young Finnish males (Kukkonen 2022, n=122; the 5-year follow-up was published in BJSM 2026, PMID 42869625, but only the title is in PubMed, so no numbers were extracted).
   - ABR ± remplissage (MacDonald 2021, 2 y; Woodmass 2024, ~4 y; GBL <15%).
   - Latarjet vs J-bone iliac crest graft (Moroder 2019, 2 y; Schulz 2025, 5 y; GBL >15%).
   - An RCT of ABR+R vs Latarjet in subcritical bone loss is under way (Khan 2024 protocol, BMJ Open, PMID 39542469). It has no results yet.
3. **Complication rates depend on how they are defined.**
   - Latarjet "overall complications" ranges from about 5% to 30%. Hurley 2021 (excluding recurrence) gives 6–7%. Cho 2023 gives 16.1%, but that figure includes apprehension and redislocation. Griesser 2013 gives 30% from Bristow-era Level IV series. Prospective capture of every event gives 26.9% (Shao 2024, arthroscopic, mainly Bristow).
   - ABR complication rates of 0.67–1.6% almost certainly reflect under-reporting in retrospective series.
   - Show the definition next to every number.
4. **RTS figures differ by up to 30 points across reviews of the same procedure.** This comes from different denominators (all patients vs athletes vs those who returned), different definitions ("any sport" vs "same level") and different follow-up.
   - Abdul-Rassoul 2019's 91.5% "return to pre-injury level" for ABR uses *athletes who returned* as the denominator. Do not set it beside Memon's 66%, which uses all athletes.
   - Prospective data are lower. In the MOON overhead athletes, 63% returned to sport and 45% returned to their prior level, against 86% / 71% in retrospective systematic reviews.
5. **Recurrence vs time.** ABR recurrence keeps rising with follow-up: about 6% dislocation at 2 y (MOON), 20.9% at 13.8 y (Do 2025), and 35% at 13 y (Delgado 2025, matched to arthroscopic Latarjet). Latarjet recurrence stays low. The pooled RR for redislocation, ABR vs Latarjet, is 2.74 (Imam 2021), and the gap widens between 6 and 10 years.
6. **Arthropathy is radiographic and mostly mild.**
   - Pooled OA prevalence is about 47% after ABR vs about 30% after Latarjet at a mean of about 11.6 y (Colson 2026). Pooled grade ≥II is 10.5% and grade III is 2.3% across all procedures.
   - Verweij 2021 found that operative and non-operative treatment have similar OA proportions, with Latarjet showing a lower degree of OA.
   - The OA reported in long Latarjet series (34–41% at 15–22 y, 61% any grade at 33–35 y in Gordins) appears to follow the natural history of dislocation. Lateral graft overhang is the main surgical risk factor (OA in 71% with overhang vs 17% with a flush graft; Lalanne 2023).
   - Conversion to arthroplasty after any stabilisation is about 1.25%, at a mean of 25 y (Ruyle 2026).
7. **Older "Bankart" comparators are often open repairs.** This applies to Hovelius 2001, to An 2016 / Bliven 2018, and to Bonnevialle 2023 (rugby). Label them as open Bankart rather than ABR.

## Domain narratives

### Return to sport
- **ABR.** RTS at any level is 81% (95% CI 74–87) and return to pre-injury level is 66% (57–74) (Memon 2018). Mean time to RTS is about 5.9 months.
  - Contact athletes: 79% RTS and 71% at pre-injury level, with 17% recurrence (vs 8% in non-contact athletes) (Saleet 2025).
  - Collision athletes (Pasqualini 2025): 89.8% RTS and 80.8% at the same level, at about 5 months.
  - About 15.6% never return. Most cite shoulder-related reasons: instability, fear or apprehension (Kim 2023).
- **ABR+R.** RTS is 86% (Davis 2023). Two meta-analyses suggest higher RTS than ABR alone (OR 2.85 any level, Ahmed 2024; Villarreal-Espinosa 2024 also favours ABR+R for pre-injury level). Gonzalez-Morgado 2025 found no difference (OR 1.08).
  - Overhead/throwing athletes are the weak spot: 46–79% (Gouveia 2023), 70.6% (Hurley 2024).
  - Time to RTS is about 7 months, from a single pooled figure.
- **Latarjet.** RTS is 88.8% and same-level return is 72.6%, at 5.8 months (Hurley 2019, 2134 cases).
  - Collision athletes: 88.2% / 69.5%. Overhead athletes: 90.3% / 80.6%.
  - Open vs arthroscopic RTS is 83.6% vs 94.0% (Abdul-Rassoul, small numbers).
  - Professional athletes after arthroscopic Latarjet: 95.7% / 87% (Brzoska 2023).
  - Failure to return is mostly psychological or lifestyle-related, plus post-operative injury (Ryan 2025; Paul 2024; Hurley 2022).
- **Head-to-head.** Most comparative studies show no RTS difference between ABR and Latarjet (Hurley 2024; Noyes 2025; Peckston 2026 in contact athletes: 89 vs 86% RTS, 78 vs 76% same level). Baur 2026 and the Kukkonen RCT favour Latarjet for full or top-level return.
- **Sex and age.** No sex difference in RTS (Nguyen 2025, OR 1.09). Valk 2025 found more consistent RTS in females, but those were ranges. In adolescents, RTS is high after every procedure, same-level return is lower, and recurrence after ABR is high (18.5%; Kasik 2019).
- **Elite vs recreational.** Only ranges are available (elite RTS 81.8–100%, Valk 2025). No pooled elite-vs-recreational contrast was found.

### Complications
- **ABR.** Very low: 0.67% overall, 0.32% frozen shoulder, 0.07% nerve, 0.05% hardware (Rodriguez 2024, 14,019 shoulders).
  - Chondrolysis is linked to intra-articular local-anaesthetic pain pumps (Wiater 2011). No modern incidence figure was found.
  - The real downside is recurrence and revision: revision 4–6% at about 5 y, 16–20% at long follow-up or in rugby players.
- **ABR+R.** Similar to ABR (0.5–1.6%).
  - Posterosuperior pain appeared in about a third of one prospective cohort (Nourissat 2011). Systematic reviews describe only pain and stiffness as complications.
  - Latarjet has about 7 times the risk of non-recurrence complications compared with ABR+R (RR 7.37, Haroun 2020; OR 6.25, Gonzalez-Morgado 2025; 7.7 vs 1.6%, Deshpande 2025).
- **Latarjet:**
  - Nerve injury is 0.7–0.9% in pooled reports, 1.3% in claims coding and 3.1% in a large single centre (axillary > musculocutaneous > suprascapular; 2/416 permanent). When actively sought, deficits reach 10–20% (Delaney 2014: 20.6% transient axillary deficits; 76.5% of patients had an intra-operative nerve alert).
  - Nonunion is about 1.3% pooled, with 13% fibrous union in a large Bristow series.
  - Osteolysis is common (25–48% with screws, 10–19% with suture-buttons) but rarely matters clinically.
  - Infection about 1.4%, haematoma 0–4.4%, intra-operative fracture 1.0%, screw removal 7.7% (single surgeon).
  - Reoperation 2.6% pooled, up to 8.7% for any cause at 2 y in claims data.
  - Arthroscopic vs open: more intra-operative complications (5.0 vs 2.9%), more revision (5.4 vs 2.4%), more persistent apprehension, less nonunion.
- **Free bone block.**
  - Recurrence and complication rates are similar to Latarjet in meta-analyses (Gilat 2021; Sulkowski 2025).
  - Iliac crest donor-site sensory disturbance in 27% (RCT).
  - Partial resorption of distal tibial allograft 36.5%. Iliac crest *allograft* nonunion 22.5% (arthroscopic).
  - Any-cause reoperation at 2 y is higher than Latarjet in claims data (13.4 vs 8.7%), but those patients were older and had more comorbidity.

### Range of motion
- ER loss at the side: ABR 6.8°, ABR+R 9.3°, Latarjet 0.8° (Gonzalez-Morgado 2025). The SDs are large (11–20°) and none of the differences is significant (ABR+R vs ABR MD 5.9°, P=.13).
- ER loss in abduction after remplissage: 11.3° (Rashid 2016) and 9° vs the contralateral side (Boileau 2012). At ≥5 y, ER in 90° abduction was 86° vs 90° pre-op (Tansey 2025).
- Elite overhead athletes lost about 5° more rotation with ABR+R than with ABR (Kirac 2023).
- Latarjet reduces internal rotation more than an iliac crest graft does (Moroder 2019 RCT).
- Very little of the ER data is measured in abduction. Most is at the side.

### PROMs and MCID
- Typical post-op scores:
  - Rowe: ABR about 89–90, ABR+R about 88–97, Latarjet about 88–90.
  - WOSI at 2 y in the RCT: 88.4% (ABR) vs 85.4% (Latarjet), up from about 56–58%.
- MCIDs:
  - Rowe 9.7 (anchor-based).
  - WOSI 254.9 points (Latarjet), or 12.8% (distribution-based, arthroscopic).
  - ASES 9.6–15.5, SANE 12.4–14.4.
- **No between-procedure difference reaches MCID.** Examples: ABR+R vs ABR Rowe +6.5; ABR vs Latarjet Rowe MD 0.22 to −7.94; ABR+R vs Latarjet Rowe −0.9 and SANE +3.4; arthroscopic vs open Latarjet WOSI 97 points; iliac crest graft vs Latarjet Rowe 3.1.
- Within-procedure gains are far above MCID for every procedure.
- Satisfaction is high everywhere: Latarjet ≥15 y 93.5%, arthroscopic Latarjet at 5 y 87%, ABR+R at 8 y 94%.
- Constant scores appear only sporadically (e.g. Brzoska arthroscopic Latarjet 87.9). Plath ABR at 13 y reports a median of 94, but it is not extracted as a record.

### Long-term arthropathy (10–35 y)
- **ABR:** 47% pooled; 60% any and 28% moderate-severe at 10.7 y (Yeo 2025); 69% any and 28% moderate-severe at 13 y (Plath 2015). OA grade did not correlate with the Constant score.
- **Latarjet:** 30% pooled. 38% at 16.6 y, 41% at 22.7 y, 34% at 22 y, and 23.5% new or progressive at 20 y (mostly stage 1). At 33–35 y: 61% any, 34% moderate or severe (Gordins).
- **ABR+R:** only 17% at about 7 y (single series). No ≥10-y pooled radiographic data were found.
- **Free bone block:** 4% progression vs 12% for Latarjet (NS); the RCT showed comparable progression at 5 y.

## Gaps and items not verified
- **Kukkonen 2026** 5-year RCT: title only in PubMed, full text is behind a subscription, so no numbers were extracted. This is a high-priority gap.
- **ABR+R:** there is no pooled "same-level RTS", no nerve-injury rate and no ≥10-y arthropathy series. Time to RTS rests on one pooled figure (7 mo).
- **Free bone block:** no pooled same-level RTS or time to RTS was found. Arthroscopic Eden-Hybinette data are small case series; I searched but did not extract them.
- **Elite vs recreational** and **age-stratified** RTS exist only as ranges or adolescent-only reviews.
- **Musculocutaneous vs axillary vs suprascapular** split and **transient vs permanent** nerve injury come from single-centre series only (Gartsman, Shah, Delaney, Woodmass). No pooled split was found.
- **Notes on the studies you named:**
  - "Hurley 2022 Latarjet complications meta-analysis" is actually Hurley 2021, JSES (PMID 33607332). Hurley 2022 is a separate OJSM paper on athletes who did not return to play.
  - Griesser 2013 exists and is used.
  - "Domos" is a 2018 Shoulder Elbow narrative review; its abstract only cites about 15% overall complications for open Latarjet. Domos also has 2019–2022 cohort papers (≥40 y, skeletally immature, HAGL) that are not extracted.
  - "Bliven" (2018, J Athl Train) is a critically appraised summary of An 2016, not new data.
  - Memon 2018, Abdul-Rassoul 2019 and Ialenti 2017 exist and are used.
  - No "Camus remplissage ROM" paper with ER numbers was found. Camus 2018 (OTSR) is an ABR vs ABR+R meta-analysis that states ER could not be assessed.
  - MOON is represented by Trinh 2019 (overhead athletes) and Wolf 2026 (2-y recurrence).
- **Data quirks to keep in mind:**
  - The Ahmed 2024 and Gonzalez-Morgado 2025 abstracts state ORs in a direction that contradicts their own conclusions. I kept the values verbatim and added a note.
  - The Bliven 2018 abstract lists Rowe "79.0 and 85.4, respectively" in an order inconsistent with its own sentence, so that pair was not extracted.
  - Lui 2025 overlaps heavily with Imam 2021 (the same large cohorts), so do not count them as independent evidence.
- **Pooled proportions** from single-arm meta-analyses carry wide CIs and high I² that most abstracts do not report. Treat point estimates as indicative.
