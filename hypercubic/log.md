# Hypercubic check for PC-6577

All times are UTC on 2026-12-17.

| Time | Record |
|---|---|
| 23:17–23:18 | Inspected [ETMC v4](https://arxiv.org/abs/1706.03017v4), its source archive, Tables 1 and 3 and Eqs. (28)–(36). The archive provides paired A60.24 figure panels and a D30.48 rest-frame panel. It supplies no second D20.48 orientation at the Fig. 1 recoil. |
| 23:18–23:20 | Examined the rotated vector paths and read vertical bar joints and caps. Paired Figs. 2 and 6 at equal plotted recoil within each observable. Deduplicated mirrored points at zero pion momentum. Checked filled and open markers in Fig. 7. Identified a closely spaced pair at 2.59606 and 2.60171 GeV² on A60.24. |
| 23:20–23:22 | Derived the opposite-momentum projection with unequal spatial components and the corresponding sensitivity to the direct cubic term. Compared the required coefficient sizes with the time-component cancellation condition. Checked the recoil assignments for the three opposite-momentum A60.24 points in each panel. |
| 23:22–23:24 | Validated the 3∶1∶1 projection and its fixed-norm information optimum. Rendered and inspected the figure. Repeated extraction from the source tarball and obtained byte-identical CSV and JSON outputs. Ruff passed. |
| 23:24 | A numerical check on 100,000 simplex points from NumPy’s default RNG with seed 6577 gave a maximum information of 2.1250654, below the derived maximum 2.1250668. The physical local secants computed from the parent comparison table are 0.834935 and 1.736676 GeV⁻². |

The [extractor](extract.py) records the five SHA-256 source hashes. The SHA-256 of [paired.csv](paired.csv) is `651524629962a9f6431184f68fd2e93e7ee78b9da748eba63f9fe9fac98f3a91`. All measured shifts here come from fitted form-factor panels. The component test is a proposed additional measurement. No raw-current covariance or continuum extrapolation is inferred.
