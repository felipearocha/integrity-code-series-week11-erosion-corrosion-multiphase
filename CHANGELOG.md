# Changelog

## [Unreleased]
- ADD: comparison with published measurements (`validation/measured/`): 90 deg
  slug-flow elbows under-predicted 2.4 to 6 times; X65 LPR rates with no run fully
  inside the NORSOK M-506 inputs; velocity exponent on a copper bend. No model
  constant or result changes. 483 tests.
- FIX (data): Kim et al. 2021 Table 2 pipe-specimen FAC rates 0.54 / 0.8 / 0.99
  mm/yr belong to 7 / 10 / 12 m/s; they were plotted at 2 / 4 / 7 m/s. Figure
  renamed to kaeri_fac_rates.png and labelled as context, not a benchmark.
- FIX (claims): the elbow shear profile is now stated as assumed and not
  validated; Kim 2021 is no longer cited for its peak locations, and the 37 deg
  figure is described as the El-Gammal 2010 abstract reports it (onset of extrados wear, not a
  peak). Component MTC factors tagged assumed (T3). No model results change.
  477 tests.
- FIX (figure): the wall-loss GIF ends just after the sand-laden case reaches the
  wall (2.50 yr, was 6 yr of mostly flat colour); the right panel shows both
  through-wall times (2.3 and 5.3 yr). 476 tests.
- FIX (standards): wall shear is held inside the NORSOK M-506 Table 3 range
  [1, 150] Pa; out-of-range Monte Carlo rows are flagged (5406 of 12,000).
- FIX (standards): Eq.22 friction exponent 0.33 as printed (was 1/3); oil/water
  viscosity per Eqs.23-26 (was a linear watercut blend).
- FIX: reference elbow wall 10.97 mm, NPS 6 Sch 80 (was 12.7 mm, the NPS 8 value).
- DOCS: 0.3 mm/yr line and 200 ppmw scenario are assumed, not P-002 values; new
  limitations (gas density, bare-steel proxy, mean-rate remaining life).
- Regenerated dataset and figures: median 9.81 mm/yr (was 11.04), p95 44.9 (was
  55.6), erosion 2.6% (was 2.3%), synergy 5.1% (was 15.4%), surrogate R2 0.988.
  Driver ranking unchanged. 475 tests. The entries below are the earlier round.
- FIX (physics): DNV bend impact angle now follows Eq.8.15, alpha = atan(1/sqrt(2 R/D)):
  30.0 deg at R/D=1.5 (was 22.2 deg), bend erosion x1.37 at that geometry. The QC gate
  and tests had pinned the old form and now use the hand value.
- FIX (physics): Folias shell parameter uses the diameter, lambda = 1.285 L/sqrt(D t)
  (was the radius, which doubled the L^2 term of Mt^2).
- FIX (standards): t_min now uses ASME B31.3 para. 304.1.2 with the outside diameter
  (was a P*R/(S*E-0.6P) form labelled B31.3); remaining life cites API 570 Sec.7.2, not API 510.
- FIX (physics): elbow field scales corrosion with the NORSOK shear exponent
  0.146+0.0324 log10(fCO2) (was an untagged 0.3 described as the NORSOK term).
- Regenerated dataset and figures: median rate 11.04 mm/yr (was 10.42), erosion 2.3% (was 1.7%),
  synergy 15.4%, surrogate R2 0.989. Driver ranking unchanged. 471 tests.
- DOCS: README equations moved to GitHub math blocks with symbols and units; section order revised.

## v1.0.0 (2026-07-01) - audit remediation, included in the tagged release
- FIX (blocker): elbow wall-loss field is clamped to the pipe wall (12.7 mm);
  hero/GIF no longer show metal loss beyond the wall and report time-to-perforation.
- FIX (physics): removed a spurious extra sin(alpha) from the DNV bend erosion
  numerator (was underpredicting bend erosion by a factor sin(alpha) ~2.6x).
- FIX: Beggs-Brill transition holdup now uses the A-weighted interpolation
  (was a flat 0.5 blend); NORSOK Eq.22 friction uses the exact cube root.
- FIX: corrosion_rate clamps fCO2 to the NORSOK [0.1, 10] fugacity window.
- ADD: ffs_api579.rsf_part5() - true API 579 Part-5 Level-1 RSF with the Folias
  bulging factor Mt (the linear proxy is retained as a screening estimate).
- ADD: QC Gate bend-erosion magnitude and G119-decompose benchmarks (14/14).
- HONESTY: elbow shear profile relabelled as a prescribed fitted shape (not
  "reproduces the experiment"); G119 synergy constants and bare-steel proxy
  relabelled T3 heuristics; surrogate_metrics.json now reports raw mm/yr error
  alongside the log10 metric; README discloses the field is CO2-corrosion-dominated
  (erosion ~2%, synergy ~15%) and that holdup/MTC are diagnostics. 466 tests.

## Initial build (2026-06-08)
- Initial release: coupled erosion-corrosion of multiphase oil & gas piping at bends.
- Erosion engine: DNV-RP-O501 Rev.4.2 (designated by NORSOK P-002 Clause 8.6.4).
- Corrosion engine: NORSOK M-506:2017 (Rev.3), 9-node Kt table, shear-stress term.
- Synergy: ASTM G119 decomposition (E0 + C0 + dCw + dWc).
- Multiphase flow: Beggs-Brill (1973) regime + holdup.
- Hydrodynamics: NORSOK wall shear (Eq.21-22), Berger-Hau mass transfer, elbow
  peak-location profile (El-Gammal 2010 / Kim KAERI 2021).
- FFS: API 579-1 Part 5 RSF + remaining life.
- 12,000-row Monte Carlo dataset; GBR surrogate (R2 ~0.99 on log10 rate).
- Cybersecurity: SHA-256 audit chain, sensor envelope validation, coefficient fingerprint.
- 460 tests passing; QC Gates 1-3 all green.
