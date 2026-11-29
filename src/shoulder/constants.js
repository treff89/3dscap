// Published constants used by the measurements. Each carries its source key (see src/evidence/refs.js).
export const K = {
  // glenoid track (Yamamoto 2007; Di Giacomo 2014): GT = 0.83 x D - d
  trackFactor: 0.83,
  // near-track: distance to dislocation (GT - HSI) under this many mm carries a higher failure risk
  // (Barrow 2022: risk rises below 10 mm; Li 2021: best cut-off 8 mm). Peripheral-track: HSI/GT >= 0.75 (Yamamoto 2020).
  periTrackMm: 10,
  nearTrackLiMm: 8,
  peripheralTrackRatio: 0.75,
  // subcritical / critical glenoid bone loss thresholds (% of inferior circle diameter)
  subcriticalPct: 13.5,
  criticalPct: 20,
  latarjetPct: 25,
  // expected intact glenoid width from glenoid height, 3D CT (Giles 2015, PMID 25908112):
  // men W = 2/3 H + 5 mm, women W = 2/3 H + 3 mm (RMSE 1.2 mm). (Owens 2013, MRI: W = H/3 + 15 / + 13.)
  gilesSlope: 2 / 3,
  gilesOffsetMale: 5,
  gilesOffsetFemale: 3,
  // glenohumeral share of arm elevation: 60 deg relative to the scapula ~ 90 deg relative to the trunk (Itoi 2026;
  // Yamamoto 2007 / Omori 2014); measured GH:ST ratios 1.7:1 (McClure) to 2:1.
  ghShare: 2 / 3,
  // individualised track (Kawakami 2019): track % of glenoid width = -0.49 x horizontal extension + 90
  kawakamiSlope: -0.49, kawakamiIntercept: 90,
  // default humeral retroversion (deg) used to define forearm direction
  retroversionDeg: 25,
};
