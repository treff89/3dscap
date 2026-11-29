# Measurement science for automated shoulder-CT bone-loss / glenoid-track tool

Compiled 2026-11-30 from PubMed (E-utilities) and open full texts (Europe PMC / PMC).
All quotes below are **verbatim** and were machine-checked against the cached abstract or full text
(`methods.json`, field `verified_verbatim` = true for all 153 records). Implementable numbers live in
`constants.json` (each with `sources` -> `methods.json` ids). Tags: **[P]** primary source verbatim, **[S]** secondary
(review quoting a primary whose full text was not accessible), **[D]** derived by me from verified inputs.

---

## 1. Glenoid bone loss on 3D CT (en face)

### 1.1 En face view: how to orient
- Sugaya: "three-dimensionally reconstructed computed tomography with elimination of the humeral head" (PMID 12728039) [P]. Itoi: "An ‘en face’ view of the glenoid using 3D CT is considered the benchmark nowadays" (28932486) [P]. Delphi consensus: "an en face view of the glenoid using 3D CT provides the most accurate method" (33453347) [P].
- **Viewing direction**: perpendicular to the glenoid articular surface. Brown 2025 built its automated ground truth by "orienting it using principal components analysis" of the segmented fossa, then "a circle was automatically fit to the inferior half of the glenoid fossa boundary" (40503596) [P]. That is the most directly reusable published automated pipeline. On MRI: place the reference line "as parallel as possible to the articular surface of the glenoid" (41283073) [P].
- **In-plane rotation (clock face)**: 12 o'clock = supraglenoid tubercle. The long axis runs to "the most inferior point of the glenoid rather than the infraglenoid tubercle because enthesopathy and anatomic variations of the infraglenoid tubercle hinder accurate localization", and "point A is used as the reference for the 12-o’clock position" (Do 2025, 41262374) [P]. Anterior is 3 o'clock on a right shoulder (mirror the left). Defects point "toward 3:01 … 90.5 degrees +/- 10.4 degrees from the 12-o'clock direction" (Saito 2005, 15827355) [P].

**Algorithm (suggested)**: segment the scapula, then extract the glenoid fossa surface (high-curvature rim). Take the PCA normal of the rim points (or a least-squares plane) as the view axis, with the normal pointing lateral. Set the in-plane up vector from the rim centroid to the supraglenoid-tubercle landmark (the most superior rim point). Project the rim to 2D.

### 1.2 Best-fit circle (BFC)
- The inferior glenoid is a circle: "In 39 of 40 scapulae, the inferior glenoid had the shape of a true circle… the center of the bare spot is not the mathematical center… differences… were very small (1.16-2.41 mm)" (Huysmans 2006, 16990019) [P]. Burkhart: the bare spot is "almost exactly at the center of the circle that was defined by the articular margin of the inferior glenoid below the level of the midglenoid notch" (11987058) [P].
- Fit regions in use: the inferior two-thirds ("best-fit circle on the inferior two-thirds of the glenoid", attributed to Sugaya 2003; Oishi 2024, 39035642) [P]; the inferior half (Brown 2025) [P]; "fits perfectly to the posterior and to the inferior part of the glenoid" (Itoi 2017) [P].
- **Biases (important for automation)**:
  - A circle fitted only to the posterior rim is too large: radius 105% and area 111% of the intact circle. It "may overestimate glenoid bone loss" (Lansdown 2018, 30037572) [P].
  - Fitting to the posteroinferior quadrant: "For a 25% of glenoid bone loss, the estimated value… was 34%". Radius 33.76 vs 29.30 mm for the inferior half (Hailong 2025, 38810912) [P].
  - Circles fitted on the affected side: "55.2% (32/58)… over- or underestimated… by >5%. In 28 of the 32 patients, the diameter of the affected side circle was overestimated" (Do 2023, 36786198) [P].
  - Contralateral COBF in models: "underestimates the area by 16% and the diameter by 5 to 7%" (Tennent 2023, 37399100) [P]. Tennent's overall verdict was "No one method stands out as being truly accurate".
  - **Net effect**: on the injured side, a BFC tends to come out too large and so overestimates bone loss, especially when the fit leans on the posterior rim. A contralateral circle tends to come out too small in phantoms. **Implementation**: run a least-squares (Kasa/Taubin) fit on the intact inferior arc only. Span posterior, inferior and the anteroinferior rim up to the defect, and reject the defect arc (RANSAC). Report the fitted arc span. Prefer the contralateral reference (§1.4).
- Inner vs outer circle: the inner (inferior BFC) diameter was 26.8 ± 3.2 mm and the outer circle (supraglenoid tubercle to inferior-most point) 35.7 ± 4.2 mm. "The ratio of inner circle to outer diameters was 0.74" (Arenas-Miquelez 2023, 35809103) [P]. The BFC diameter line sits at 67.8% of glenoid height (Makovicka 2024, MRI, 37419223) [P]. However, a circle sized at 2/3 of height "resulted in a mean underestimation of bone loss of 9.4 percentage points" on CT models (Lancaster 2025, 41027594) [P]. Use this only as a sanity check.

### 1.3 Quantification formulas (with circle centre C and radius R)
| Method | Formula | Source |
|---|---|---|
| Linear width (Sugaya-linear / Itoi) | GBL = d/D ×100. D = diameter perpendicular to the long axis; d = defect width on the same line. "expressed as d/D x 100 (%)" | 28932486 [P]; 41625505 [P] |
| Bare-spot distance (Burkhart/Lo) | GBL = (B − A)/2B ×100. A = C→anterior rim, B = C→posterior rim | Herman 2024, 38529290 [S] |
| Barchilon depth/radius | h = perpendicular distance C→eroded edge. θ = 2·acos(h/R); GBL_area = (θ − sin θ)/(2π) | 18523766: "a 5% area defect corresponds to 0.8 … of the radius…, while a 20% area defect corresponds to 0.5" [P]; the formula is circular-segment geometry, which gives 5.2% and 19.6% at those points [D] |
| Area / missing area (PICO when the circle comes from the contralateral side; "Sugaya" area when it comes from the ipsilateral side) | GBL = area(circle ∖ fossa outline)/area(circle) | Tennent 2023 definitions [P]; Baudi 2005, 16422240 [P]; Bois 2012: Pico most accurate on 3D CT (23019250) [P] |
| Griffith (contralateral width) | GBL = 1 − W_inj/W_contra (maximum width). "a comparison of maximum glenoid width with that on the contralateral side was the best discriminator" | 12704062 [P] |
| Chuang glenoid index | GI = D_inf,inj / D_inf,contra; **GI ≤ 0.75 → Latarjet** (96% agreement with arthroscopy) | 18375267 [P] |

Accuracy of best-fit variants (Brown 2025, 40503596) [P]: "the missing area method overestimated GBL by 1%, while the ratio method and diameter method overestimated GBL by 2.4% and 6.3%". RMSE was 3.6%, 5% and 7.9% respectively. Linear methods "may overestimate glenoid bone loss by as much as 7%" versus area or arthroscopic methods (38529290) [S]. Systematic review: "Best-fit circle methods (glenoid width or Pico surface area)… were accurate" (30835517) [P]. **Recommendation**: make the missing-area method primary and report the linear d/D alongside it, because the glenoid track needs d in mm.

Note on naming: "Griffith index" is described inconsistently. Herman 2024 describes a height/width ratio with 0.7 as normal, whereas Griffith 2003/2008 compare maximum width with the contralateral side. Implement the contralateral width ratio.

### 1.4 Expected native width (no usable contralateral side)
- **The "1/3·height + 15 / 13 mm" formula is Owens 2013 (MRI), not Giles.** Owens: "Glenoid Width = (1/3 Height) + 15 mm. Female… W = 1/3 H + 13 mm" (23339835) [P].
- **Giles 2015 (CT, 3D models, 90 normal shoulders)**: "for men, glenoid width = 2/3 × glenoid height + 5 mm; for women, glenoid width = 2/3 × glenoid height + 3 mm". RMSE was 1.2 mm, versus 1.5 mm for the MRI formula applied to CT (25908112) [P].
- External validation (Verweij 2024, Japanese CT, 38467182) [P]: their own fit "native glenoid width = 0.75 × glenoid height - 0.61" had an absolute error of 5% ± 4%. "The formulas by Giles et al… demonstrated absolute average measurement errors of 10% ± 7%". Conclusion: "preference goes to methods that use the contralateral side as reference."
- Bizdikian 2024 (Lebanese CT): M W = 6.1 + 0.51H + 0.03·age; F W = 4.55 + 0.51H + 0.03·age (38911121) [P]. Its table also lists Chen (China) M 0.5H+7, F 0.45H+7; Rayes 0.7H+2.5; Ohl 0.7H+0.8 [S].
- Itoi 2026 (Tohoku): "the contralateral comparison technique exhibits superior reliability" (42380329) [P].

### 1.5 Thresholds
- Subcritical: "bone loss above 13.5% led to a clinically significant decrease in WOSI" (Shaha 2015, 25883168) [P].
- Critical: Itoi 2000 gives 21% of glenoid **length** in an anteroinferior cadaver model (10653082) [P]. An anterior defect of 25% of glenoid **width** is critical (Itoi 2017) [P]. The inverted pear is "at least 25% to 27% of the width of the inferior glenoid" (Lo 2004, 14760350) [P]. Consensus is to graft at >20% (33453347) [P].
- Sugaya fragment classes: "large (>20% of the glenoid fossa), medium (5% to 20%), or small (<5%)" (12728039) [P].

---

## 2. Glenoid track

### 2.1 Definition, factor and position
- **Yamamoto 2007 (cadaver, 17644006)** [P]: "With the arm in maximum external rotation, horizontal extension, and 0 degrees, 30 degrees, and 60 degrees of abduction…". "The medial margin of the glenoid track was located 18.4 +/- 2.5 mm medial from the footprint, which was equivalent to **84% +/- 14%** of the glenoid width" (measured at 60°).
- **The 60° is glenohumeral**: "0°, 30°, and 60° of elevation relative to the scapula—corresponding to approximately 0°, 45°, and 90° relative to the trunk—while maintaining maximal external rotation and horizontal extension" (Itoi 2026, 42380329) [P].
- **Omori 2014 (in vivo open MRI, 30 volunteers, 24681398)** [P]: supine, "from 0° to maximum abduction, keeping maximum external rotation and horizontal extension"; widths "at 60°, 90°, 120°, and 150° of abduction were 20.7 ± 4.5 mm, 19.4 ± 3.9 mm, 18.9 ± 2.7 mm, and 18.7 ± 2.5 mm (89%, **83%**, 82%, and 81% of the glenoid width)". Itoi 2017: "84% of the glenoid width in cadaveric shoulders and was 83% of the glenoid width when the arm was at 90° of abduction in live shoulders" (28932486) [P].
- **Use 0.83**, the clinical standard. It is defined at 90° arm (thoracohumeral) abduction, which is about 60° glenohumeral, with maximal ER and horizontal extension. Kawakami 2019 used "90° of abduction and 90° of external rotation" with maximum horizontal extension (30870033) [P].
- Track width definition: "the distance between the medial margin of the glenoid track and the medial margin of the footprint of the rotator cuff" (Itoi 2017) [P]. In vivo: "The distance from the anterior rim of the glenoid to the medial margin of the footprint of the rotator cuff tendon" (Kawakami 2019) [P].

### 2.2 GT formula and workflow (3D CT)
- "we measure the width of the intact glenoid and calculate 83% of the glenoid width (0.83D)… the defect width ‘d’ needs to be subtracted… (0.83D - d). We apply this width (0.83D - d) to the posterior view of the humeral head" (Itoi 2017) [P].
- Itoi 2026 [P]: "a mirror-image profile of the contralateral glenoid is superimposed… The true glenoid track width is subsequently projected onto the posterior aspect of the humeral head. The dotted line 'G' designates the medial margin of the glenoid track, whereas the dotted line 'R' indicates the medial margin of the rotator cuff footprint."
- With a best-fit circle (MRI/CT): "D… the glenoid fit to a perfect circle… 'd'… measured from the edge of the glenoid to the rim of the perfect circle" (Herman 2024) [P].

### 2.3 Hill-Sachs interval (HSI): direction and footprint margin
- Di Giacomo 2014 (24384275): only the abstract is accessible. It confirms the on/off-track paradigm but **not** the HSI wording. The definitions below come from reviews citing Yamamoto 2007 and Di Giacomo 2014 [S]:
  - "represents the width of the Hill-Sachs lesion (mm) plus the width of the intact bone bridge (mm) between the rotator cuff attachment and the lateral margin of the Hill-Sachs lesion" (Herman 2024) [S].
  - Direction: "identify the cut where the HSL extends more medially. Then draw a line from the most medial aspect of the HSL to the most medial aspect of the rotator cuff attachment". Also, "the bone bridge must be included in the HSI measurement" (Mazzocca 2025, 41283073) [P].
  - Kurokawa 2013 (Itoi group, CT): "An image in the plane perpendicular to the rotator cuff attachment was reconstructed… the maximum distance from the medial margin of the Hill-Sachs lesion to the medial margin of the rotator cuff footprint was measured" (23466174) [P].
  - Footprint hidden by the lesion: "we propose a method to draw an imaginary line connecting 2 landmarks" (Itoi 2024, 38735636) [P]. The landmarks are not given in the abstract.
- **Algorithm**: on the posterior view of the head (the view along the axis used in the provocative pose), find the medial boundary of the cuff footprint. This is the articular-margin edge of the greater tuberosity, the line R. Measure HSI as the maximum perpendicular distance from R to the most medial point of the lesion rim. This is the same direction as the track width, i.e. medial from R. **On-track if HSI < GT; off-track if HSI > GT** ("if GT > HSI, this is an “on-track lesion,” and if GT< HSI, then it is considered an “off-track” lesion", 41283073) [P]. CT shows bone only, so R must be inferred as the bony articular margin of the greater tuberosity. Mulleneers 2021 found MPR measurement of HSI more reproducible than 3D (33270465) [P].

### 2.4 Distance to dislocation ("DTO") and peripheral/near track
- The term is **DTD** (Li 2021, JBJS, 33764924) [P]: "the distance from the medial edge of the Hill-Sachs lesion to the medial edge of the glenoid track"; "a threshold value of 8 mm could best predict failure (AUC = 0.73)". This is the "near-track" lesion (DTD < 8 mm).
- Formula and sign: "DTD = glenoid track width – Hill-Sachs interval. A DTD of > 0 indicates an “on-track” lesion…, whereas a DTD of ≦ 0 indicates an “off-track” lesion" (Yamamoto 2024, 38707566) [P].
- Barrow 2022 (36472485) [P]: "Below a DTD threshold of 10 mm, the recurrent dislocation rate increased exponentially. Up to a threshold of 24 mm, the failure rate for collision athletes remained >12.3%".
- Verweij 2023 (military): "no predictive power of DTD for recurrence (area under the curve = 0.49)" (36368476) [P].
- **Peripheral-track** (Yamamoto 2020, 31756135) [P]: Hill-Sachs occupancy HSO = HSI/GT. Zones are <25%, 25–<50%, 50–<75% and ≥75%. Zone 4 (≥75%) is "peripheral-track" and gives a worse WOSI without more recurrence. No "peri-track" term was found; this is the corresponding concept.
- H/G ratio = HSI/GT ≥ 0.7, with sensitivity 0.74 and specificity 0.71 for recurrence (Yang 2018, 29654932) [P].
- HSI can be reported in mm (anatomical) or normalised. Normalise as HSO (= HSI/GT, the H/G ratio) rather than as % of glenoid width.

### 2.5 Individualised ("modified") glenoid track
- Kawakami 2019 (not "Yamamoto 2019"), 30870033 [P]: "Y = -0.49 X + 90, where X is the horizontal extension angle (degrees) and Y is the glenoid track width (percentage of glenoid width)". X is the active horizontal extension of the uninvolved shoulder, sitting, in abduction and ER.
- Yamamoto 2024 Table 1 (38707566) [P]: HE −15° → 97%, −10° → 95, −5° → 93, 0° → 90, 5° → 87, 10° → 85, 15° → 83, 20° → 80, 25° → 78, 30° → 75%. Negative values are horizontal flexion. 15° of HE reproduces the standard 83%.
- Cadaver: "The horizontal flexion/extension motion was demonstrated to affect the glenoid track width more than the internal/external rotation motion" (29292122) [P].
- Dynamic dual fluoroscopy at 90° ER (Wu 2022, 36300554) [P]. Static: 101/92/84/78/77% at 30/60/90/120/150°. Dynamic backswing: 88/81/72/69/68%.

### 2.6 Engagement and validation
- Burkhart & De Beer 2000 (11027751) [P]: "“engaging” Hill-Sachs lesion… engaged the anterior glenoid with the shoulder in abduction and external rotation". The specific 90°/90° numbers are **not** in the abstract; the full text was not accessible.
- Engagement should be judged after the Bankart repair: post-repair engagement was "only 7.1%… markedly lower than the 34–46%" seen pre-repair (42380329) [P].
- Outcomes: off-track failure was 75% vs 8% on-track (Shaha 2016, MRI, 27852909) [P], and revision 33% vs 6% (Locher 2016, 27161511) [P].
- Posterior instability "reverse glenoid track": 80–92% measured from the subscapularis footprint (42380329) [P].

### 2.7 3D contact-path research (for the animation)
Glenoid contact "shifted from the inferomedial to the superolateral portion of the posterior aspect of the humeral head" (17644006; reproduced in vivo, 24681398) [P]. The open-MRI contact pattern moved "from the central part to the posterior in the midrange of abduction" (Sahara 2007, 17196721) [P].

---

## 3. Hill-Sachs lesion

- **Width/depth (Cho 2011)**: on the axial slice of the largest lesion, draw a virtual circle on the head. "The width was defined as the distance between both ends of the Hill–Sachs lesion where the bone defect was located on the circle. The depth was defined as the longest length between the bottom of the lesion and the corresponding arc. Each measurement was divided by the diameter of the humeral head" (review 31057952) [S]. Engaging lesions: "mean width was 52%… mean depth was 14%… of the humeral head diameter on axial images" (21398576) [P].
- **Hill-Sachs angle**: "the angle between the line passing through the deepest groove of the HSL and the longitudinal axis of the humeral shaft on the true posteroanterior on 3D CT" (31057952) [S]. It was "25.6° ± 7.4° in engaging lesions… than 13.8° ± 6.2° in nonengaging lesions" (21398576) [P]. Large off-track lesions had HSA 33.16° vs 26.20° (39640184) [P]. The bicipital angle (location) did not predict engagement (21398576) [P].
- **Hardy index** = depth/head radius (p/r ×100%), with a 20% cut-off for remplissage (30258824) [P].
- **Kralinger quotient**: width × depth × length on radiographs. "Grade: I <1.5 cm2; II 1.5-2.5 cm2; III > 2.5 cm2" (26187270) [S].
- **Calandra**: "grade-1… articular cartilage alone; grade-2… extends to the subchondral bone; grade-3… sizable subchondral defect" (40656672) [S]. It has poor reliability, as do Franceschi grades (34398261) [P].
- **Rowe**: mild 2 × 0.3 cm, moderate 2–4 × 0.3–1 cm, severe >4 × >1 cm (28979604) [S].
- **Volume/3D**: mean depth 3.3 mm, width 16.0 mm, volume 449.2 mm³, and medial border 17.2 ± 4.4 mm from the medial cartilage edge (Golijanin 2021, 34052369) [P]. Off-track lesions had volume 603 vs 434 mm³ (39640184) [P].
- **Critical size (review summary)**: ">20% of the humeral head articular surface, with a depth greater than 16% of the humeral head diameter, a volume greater than 250mm3 or 1000mm3 or… more than 5/8 of the humeral head radius" (28979604) [S]. Kaar 2010: "stability decreases at a 5/8 radius defect" (20194958) [P].
- **Articular arc loss %** correlates with axial width, r = 0.83 (Assunção, via 31057952) [S].
- **Location**: "between 0 and 24 mm from the top of the humeral head… overlaps the bare area if it extends beyond 19 mm" (Saito 2009, 19301017) [P]. Axial clock (12 = anterior, 3 = medial): top 6:46, bottom 8:56; mean 22 mm wide × 5 mm deep [S]. Extension below the equator (lower-edge angle >90°) gave OR 3.29 for recurrence in on-track lesions (Cong 2024, 38164666) [P].
- **Cuff footprint medial margin**: on 3D CT this is the bony articular margin of the greater tuberosity. Its relation to the track is 18.4 ± 2.5 mm to the track's medial margin (17644006) [P]. Wu 2022 used MRI "to delineate the medial margin of the rotator cuff insertion" [P]. No absolute normative distance of the footprint from the head apex was found.
- CT accuracy: "Observers consistently underestimated width in all imaging planes" (21493104) [P]. 3D CT is reliable (ICC 0.856–0.975) but may slightly underestimate size (29198939) [P]. CT misses purely chondral lesions (25231817) [P].

---

## 4. Normative anatomy

| Measure | Male | Female | Source |
|---|---|---|---|
| Glenoid H / W, MRI, young US athletes | 42.7 / 27.1 | 37.9 / 23.1 | Owens 2013, 23339835 [P] |
| Glenoid H / W, 3D CT, Japanese >50 y | 38.6 / 29.4 | 33.1 / 24.4 | Matsuki 2019, 30579647 [P] |
| Glenoid H / W, 3D CT, Lebanese | 35.9±3.0 / 25.6±2.4 | 31.4±2.1 / 21.8±1.6 | Bizdikian 2024, 38911121 [P] |
| Glenoid H / lower-half W (mixed) | 39±3.5 / 29±3.2 | – | Iannotti 1992, 1583043 [P] |
| Inferior BFC diameter (sex not split) | 26.8±3.2 | – | Arenas-Miquelez 2023 [P] |
| Head radius, coronal / transverse, 3D CT, N. Chinese | 24.93±1.31 / 23.28±1.16 | 21.62±1.23 / 20.19±1.0 | Zhang 2023, 36647099 [P] |
| Head radius, coronal (mixed) | 24±2.1 (range 19–28) | – | Iannotti 1992 [P]; Hertel P10–P90 21–26.5 [P] |

- Ethnicity: "Asians exhibited 4.1 mm smaller glenoid AP diameters than African-Americans" (Piponov 2016, 27106214) [P]. No size difference was found between Black and white subjects in Churchill 2001 (11517362) [P].
- Version and inclination: 3D CT automatic, version −6° ± 4° and inclination 7° ± 5° (Gauci 2020, 32807728) [P]. Churchill 2001: 1.23° retroversion [P]. Friedman 2D CT: 2° anteversion, range 14° ante to 12° retro (1522089) [P]. Matsuki: about 3° retroversion and 3° superior inclination [P]. Values depend on method and reference plane, so state the definition you use.
- Head–glenoid relationship: the glenoid coronal radius is 2.3 ± 0.2 mm greater than the head's (Iannotti) [P]. The glenoid best-fit sphere radius is 1.5 × the humeral one (Gauci) [P]. Conformity index is 0.72 coronal and 0.63 sagittal (McPherson 1997, 9144597) [P]. The head is elliptical peripherally: the axial radius is about 2 mm less than the coronal (Iannotti) [P].
- **Side-to-side symmetry**: "The normal side-to-side glenoid width variation was small (0.46 +/- 0.81 mm)" (Griffith 2008, 18430839) [P]. "no side-to-side difference in glenoid length (p =0.53), width (p =0.42), area (p =0.36), or circumference (p =0.73)" (Shi 2013, 24077754) [P]. "the side-to-side difference is < 1% of the length and width" (Itoi 2017) [P]. Sugaya 2003 found no side-to-side differences [P]. The humerus is also symmetric (Zhang 2023) [P].

---

## 5. Kinematics for the animation

- Scapulohumeral rhythm (GH:ST):
  - Inman 1944 gave 2:1 from 2D radiographs (cited verbatim in 41909783) [S].
  - Poppen 1976: "5:4 after about 30 degrees of abduction"; the centre of rotation is "within six millimeters of the geometric center of the humeral ball" (1254624) [P].
  - McClure 2001 (bone pins): 1.7:1, with scapular upward rotation 50°, posterior tilt 30° and ER 24° (11408911) [P].
  - Ludewig 2009: clavicular posterior rotation 31° and acromioclavicular posterior tilt 19° (19181982) [P].
- **90° arm elevation is about 60° GH**: Itoi 2026 [P]. This is consistent with r ≈ 1.7 (90·1.7/2.7 ≈ 57°) [D].
- Translations:
  - Superior 2.1 mm up to 105°, then 0.9 mm inferior; humeral ER of 14° up to 60° (Matsuki 2012, 22030448) [P].
  - Anterior 2.4 mm from 0–90°, then posterior 1.4 mm from 90–150° (Sahara 2007) [P].
  - AP range 6.0 mm and SI range 2.5 mm across positions including 90° abduction with maximum ER (Massimini 2012, 22741601) [P].
  - Passive open MRI: inferior 1.58 → 0.36 mm and posterior 1.55 → −0.07 mm (Graichen 2000, 10708782) [P].
  - Obligate anterior translation with flexion and posterior with extension (Harryman 1990, 2229109) [P].
  - First-time dislocators sat 2.29 mm more anterior (not significant) (28123261) [P].
- Provocative pose: 90° abduction, 90° ER, then maximal horizontal extension (Kawakami 2019) [P]. GT width depends on horizontal extension (§2.5).
- **Gap**: I could not verify a numeric norm for maximal ER at 90° abduction; Barnes 2001 reports it, but its abstract is qualitative only. Expose it as a parameter (default 90°, the studied test position).

**Animation rule [D]**: HT elevation E. For E ≤ 30°, GH ≈ E. Above that, GH = 30 + (E−30)·r/(1+r) with r = 1.7 and ST = the remainder. Rotate the humerus about the fitted head-sphere centre, within the 6 mm Poppen tolerance. Optionally add ≤2 mm of AP translation. At the end-pose (GH ≈ 60°, ER 90°, horizontal extension X), draw the projected track (factor = −0.49X + 90%) on the posterior head and highlight the lesion if HSI > GT.

---

## 6. MRI equivalents

- **En face on MRI**: a sagittal-oblique slice parallel to the glenoid face, with the circle on the posterior-inferior rim. D and d are measured as on CT (Mazzocca 2025) [P]. Huijsmans 2007: "Measurements can be done with 3D CT scans as well as MRI" (18061117) [P]. Gyftopoulos 2012: MRI error was "mean, 3.44%" (22997381) [P].
- 2D MRI vs CT: no difference in best-fit width loss, 15.02% vs 13.38% (Sgroi 2022, 35452020) [P]. In a cadaver study, however, MRI estimation was least reliable (kappa 3D CT 0.50 vs MRI 0.27; Bishop 2013, 22996361) [P].
- On/off-track on MRI: "accuracy… 84.2%", sensitivity 72.2% and specificity 87.9% (Gyftopoulos 2015, 26397335) [P]. HSI differs between CT and MRI (p = 0.016; 34398261) [P]. "the exclusive availability of axial planes frequently exaggerates the Hill-Sachs interval… overdiagnosis of off-track lesions" (Itoi 2026) [P].
- **Validated 3D MRI bone models**:
  - Two-point Dixon, cadaver equivalence (Gyftopoulos 2013, 22829026) [P].
  - Threshold-segmented 3D MRI, 95% limits of agreement −5 to 6% (Lansdown 2019, 30733040) [P].
  - 3D MRI GBL 6.5% vs CT 6.6% (Vopat 2018, 30396796) [P].
  - **ZTE**: CCC 0.999 vs CT (Thiru 2026, 41625505) [P].
  - **DL-ZTE**: GT mean difference 0.08 mm, HSI −0.07 mm (Carretero-Gómez 2025, 39572485) [P].
  - **FRACTURE**: on/off-track κ = 1.00, GT 18.02 vs 18.08 mm (Cui 2024, 38154531) [P].
  - CT-like FRACTURE/T1 GRE/UTE: GBL 20.3–20.6% vs CT 20.3% (Feuerriegel 2023, 37453986) [P].
  - CNN MRI segmentation: Dice humerus 0.95, glenoid 0.86 (Cantarelli Rodrigues 2020, 33033803) [P].
  - No validation of "black bone" specifically was found.

---

## Caveats / not verified
1. The HSI wording comes from reviews; Di Giacomo 2014's full text was not accessible. The two landmarks for Itoi's 2024 "imaginary line" are unknown.
2. The Burkhart & De Beer engagement angles (90/90) are not in the abstract.
3. Calandra, Kralinger, Rowe and Hall definitions are secondary.
4. I found no sex-specific normative best-fit-circle diameter and no numeric ER-at-90° norm.
5. Most series are single-population (US military, Japanese, Lebanese, Chinese). Any height-based width formula carries roughly ±5–10% error (Verweij 2024).
