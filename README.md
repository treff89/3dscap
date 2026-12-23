# 3D Shoulder Instability

**Shoulder CT (or MRI) → glenoid bone loss, Hill-Sachs lesion, glenoid track, engagement in 3D, and evidence-based outcomes — entirely in your browser.**

Live site: **https://treff89.github.io/3dscap/**

Drop a shoulder CT: the injured side alone, a CT that includes both shoulders, or two CT series (injured + other side).

* **En face glenoid, humerus removed.** The glenoid face is traced automatically and shown en face with the best-fit
  circle on the posterior-inferior rim of the inferior two-thirds, the missing anterior bone shaded, and bone loss by
  width (d/D) and by area. With both shoulders scanned, the other side's glenoid is mirrored and registered on the
  posterior-inferior rim to give the *true* bone loss.
* **Hill-Sachs.** The humeral head's articular surface is fitted with a sphere; the lesion is the depression below it on
  the articular side of the anatomical neck. Depth, size, volume, orientation, bone bridge and the Hill-Sachs interval
  (HSI: from the lesion's medial margin to the cuff footprint, across the posterior head).
* **Glenoid track.** GT = 0.83·D − d (Yamamoto 2007; Omori 2014; Di Giacomo 2014). On/off-track, distance to dislocation
  (near-track < 8–10 mm; Li 2021, Barrow 2022), peripheral-track (HSI/GT ≥ 0.75).
* **Tracking animation.** The humerus turns about its head centre through elevation, external rotation and horizontal
  extension (automatic playback, key frames, or drag the arm with the mouse). The head is coloured where the glenoid
  covers it; the Hill-Sachs lesion turns amber under the glenoid and the anterior rim turns red when it falls into the
  lesion (engagement).
* **Outcomes.** Age and sex are read from the scan (age in whole years; no dates kept). With sport, level, episodes and
  laxity, a transparent literature-derived model gives recurrence for arthroscopic Bankart, Bankart + remplissage and
  Latarjet (80% intervals), with return to sport, complications, reoperation, nerve injury, ER loss and arthropathy from
  pooled studies. Every number is traceable to PubMed records in `research/` (verbatim quotes, PMIDs).
* **MRI**: semi-automatic — mark the glenoid rim on the sagittal slice (and optionally the HSI); the same arithmetic.

> Not a medical device. For education, audit and research. Check every measurement on the images.

## Privacy: nothing is uploaded

The site is static. Reading, anonymisation, decoding, segmentation and measurement run in a Web Worker on your device.
The page's Content-Security-Policy is `connect-src 'none'`: the browser refuses every outgoing request, so a scan cannot
be sent anywhere. DICOM headers are whitelisted as they are read (geometry, pixel encoding, age in years, sex); names,
IDs, dates, institutions and UIDs are discarded.

## Development

```
npm install
npm run dev      # http://localhost:8080
npm test
npm run build    # -> dist/ (deployed to gh-pages by GitHub Actions on push to main)
python3 tools/build-evidence.py   # re-bundle research/*.json into src/evidence/evidence.json
```

Code: `src/dicom` (anonymising DICOM reader), `src/core` (resampling, morphology, marching cubes), `src/shoulder`
(segmentation, glenoid, humerus/Hill-Sachs, kinematics, synthetic phantom), `src/evidence` (outcome model),
`src/app` (page, three.js viewer, MRI mode). The DICOM reader and volume/mesh code come from the author's RSA Check and
3D Bones projects.

Evidence: `research/recurrence-model.md`, `research/outcomes-notes.md`, `research/methods.md`.

## Licence

[GNU Affero General Public License v3.0](LICENSE) (AGPL-3.0). Third-party parts keep their own licences: three.js, dicom-parser, fflate, meshoptimizer and the Cornerstone codecs (all MIT/BSD).
