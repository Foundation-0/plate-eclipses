# Which periods do the ASASSN-21co plates still allow?

Three faint plates and the 2021 timing admit four families of periods between 1,000 and 45,000 days.
Two normal plates, dsb764 and dsb920, remove the third and fourth harmonics. **Half the published
period still works.** This matters because both surviving families predict an eclipse in early 2033.
Only the shorter one predicts another in February 2027.

This offline study uses the [derived plate table](../../results/asassn21co_plates.csv) and
[epoch estimates](../../results/asassn21co.json). The 1902 event still rests on one plate.
The exact statements below are conditional on how we interpret these observations.
All injected signals, defects and grid counterexamples are synthetic.

## A continuous period test

| Family | Compatible period in days | Next centre after 2021, JD | Centre in 2033, JD |
|---|---|---|---|
| Long | [4339.693656, 4344.253656] | [2463626.193656, 2463636.753656] | Same, 28 January to 8 February |
| Half | (4231669411/1950000, 2172.126828] | (4799840344411/1950000, 2461464.626828] | (2402036006911/975000, 2463636.753656] |

Parentheses exclude a contact. The shorter period starts just above 2170.086877 days and gives
a first recurrence on 20–28 February 2027. The long-period enclosure includes the repository's
3 February 2033 prediction. These are feasible ranges under hard constraints, with no assigned
coverage probability.

* Start with detections marked `used_in_eclipse_fit`. For the binary labels require at least three
  comparison stars and at least 80% detected. Call a plate dim at ΔB ≥ 0.60 mag and bright at
  |ΔB| ≤ 0.25 mag. This leaves b29521, dsb1716 and dsb1725 dim and 305 plates bright.
  Intermediate readings and non-detections supply no label. A limiting magnitude alone cannot
  certify a bright star.
* Lowering the comparison threshold to 60% gives the same intervals. At 40%, bi1569
  (ΔB = 0.682, two comparisons detected out of five) joins the dim set. **No period fits
  all four dim labels**, even before imposing the bright constraints. This is a sensitivity
  of the model. The inconsistency alone cannot diagnose a defective plate.
* Treat the assumed 2021 and 2009 timing scales as hard radii, JD 2459289.5 ± 3 and
  2454944.5 ± 5 days respectively. Allow any integer cycle count between them.
  The 2009 constraint leaves both period bands intact. The historical centres fitted using
  the published period are omitted to avoid imposing those cycle counts.
* Let the full **core** duration D range from 23 days of totality to the 39.6 days used by
  [the scan](../../src/period.py), 60% of the 66-day event. These cuts and the box profile
  are modelling choices. Plates on the wings can be bright under this definition.

For a time t, [windows.py](windows.py) enumerates every nonnegative cycle k allowed by
`t₀_low − t − D_max/2 ≤ kP ≤ t₀_high − t + D_max/2`. A dim plate needs
`|t₀ − kP − t| ≤ D/2` for some k. A bright plate needs a strict inequality in the opposite
direction for every k. Branch on those alternatives and eliminate t₀ and D/2 by pairing each
linear lower bound with every upper bound (Fourier–Motzkin elimination). A strict parent makes
the resulting inequality strict. Each surviving projection is an entire interval. Substituting
`t₀ = x − mP` gives the projection onto the future centre x while preserving correlations.

[The certificate](findings.json) lists the excluded intervals, individual bright vetoes and
cycle counts in dim-plate order followed by 2009. The three bright constraints b38867, dsb764
and dsb920 suffice to reproduce the period projection. The first trims the lower end of the
half-period band. To exhibit a solution at any surviving period, interpolate the recorded
(P, t₀, D) triples on either side of the midpoint. At an open end the triple is only a limit.
[Tests](study_tests.py) check the same pair of bracketing cycles for each bright plate along
both segments. All bounds use rational arithmetic on the exported decimal precision.

### Where a uniform grid fails

[Two controlled examples](grid.py) place dim and bright contacts nearly a century from a fixed
epoch. At 4,058.30 days the only compatible interval is (4058.295, 4058.305). Even 100,000 equal
steps from 3,000 to 45,000 jump from 4057.98 to about 4058.40. At 4,343.27 days the surviving
interval is [4343.26, 4343.28] plus its one-third copy. **All three binary64 grids** with 10,000,
50,000 and 100,000 steps including both endpoints miss every island in both cases.

For fixed epoch and duration [screen.c](screen.c) independently sweeps every contact
`(lag ± D/2)/k` in integer millidays, comparing ratios by cross multiplication. It checks ties
as points separately from the gaps. The entire resulting union must equal the Python projection.
The screener rejects inputs above 10⁹ ticks or 65,536 contact entries including domain ends.
The examples demonstrate a sampling failure even with accurate arithmetic. They make no claim
that the repository's adaptive scan missed these stars.

## Two locally isolated fits

For each good detection put `u = t − t₀ − nP` for the nearest cycle n and
`f = δ w²/(w² + u²)`. Over all 574 detections minimise

```
L = ½ Σ [(f − ΔB)/0.17]² + ½ Σ_modern (u/σ)² + ½ [(δ − 0.75)/0.17]² .
```

The last term regularises the depth–width tradeoff at the [export model](../../src/export_plates.py)
depth using one plate scatter as a scale. The same penalty applies to both aliases.
The two modern times carry their assumed scales as soft constraints here.

| Local solution | P (days) | t₀ (JD) | δ (mag) | w (days) | Enclosure of L |
|---|---:|---:|---:|---:|---|
| Long | 4342.548244 | 2459290.530113 | 0.939983 | 8.136577 | [261.88927, 261.88929] |
| Half | 2171.275278 | 2459290.525011 | 0.938159 | 8.246986 | [261.62727, 261.62729] |

[Rational Newton iterations](profile_fit.py) propose centres for the normal equations
`g = ∇L = Σ r ∇r = 0` with scaled residuals r. The [independent verifier](profile_verify.py)
reads the evidence again, differentiates `f(w² + u²) = δ w²` twice and bounds the full Hessian H,
including residual curvature. It checks that cycle assignments cannot change in either box.
Rational sums use outward rounding at 10⁻¹⁸ to limit denominator growth.

For each centre c take a box X of radius 10⁻⁷ per coordinate and invert the midpoint of H(X)
exactly to obtain Y. Each coordinate of `|Yg(c)| + 10⁻⁷ |I − YH(X)| 1` is strictly below
10⁻⁷. Thus the Krawczyk map is interior and contractive. Positive interval Schur pivots
certify strict minima. The radius measures numerical isolation. Observational uncertainty
is much larger. The half-period loss is lower by **more than 0.26199** in this comparison.
Neither a global minimum nor an orbital identification follows.

With just two synthetic exact centres 36,525 days apart and equal central depths of 0.75 mag,
every `P = 36525/k` for positive integer k gives zero loss at any positive width. The Hessian
has rank three including the timing terms. The continuous width ambiguity and discrete cycle
ambiguity are distinct reasons to withhold a unique ephemeris.

## What survives 10,000 permutations?

[The original 40 shifted epochs](../../results/period_scan_asassn21co.txt) give a smallest
plus-one p of 1/41. The first Holm threshold for [31 targets](../../results/events.txt)
is 0.05/31. Here [scan.c](scan.c) fixes the dates and the 2021 anchor and shuffles the
574 good residuals **within each of eight plate series**. It uses the adaptive spacing
of the original scan rounded to 10⁻⁵ day, 19,737 periods from 3,000 to below 45,000 days,
a closed 19.8-day half-core and at least three in-core detections. This changes the null,
the score and the observation set. The shorter alias lies outside this scan.

| Score | First best period (days) | Null maxima ≥ observed | Plus-one p | Holm upper bound |
|---|---:|---:|---:|---:|
| BLS | 4340.47726 | 0 | 1/10001 | 31/10001 |
| Median | 3253.85744 | 107 | 108/10001 | 3348/10001 |
| Huber | 4340.47726 | 0 | 1/10001 | 31/10001 |

The first BLS maximum and 4343.3 days select the same three dim plates. The median favours a
fold containing the two 1985 dim plates and **normal** dsb1737. A majority can be just two plates.

For m of n plates in the fold, the score is `m(n−m)/n × max(0, contrast)²`.
BLS uses the inside minus outside mean. The median uses the inside minus pooled median.
The exploratory Huber score applies the mean contrast to residuals centred on the pooled
median and clipped at ±0.60 mag. Membership uses integer ticks and scores use doubles.
Each permutation repeats the full maximisation, with the earliest trial winning ties.
The scanner uses Fisher–Yates with rejection-sampled SplitMix64 draws, seed 1 for the target.

[Calibration](calibration.py) uses `p = (1 + exceedances)/10001`. In increasing p order take
the running maximum of `(32 − rank)p`, starting at rank one and capping at one. Only ASASSN-21co
has a checked-in plate series, so setting the other 30 p-values to one gives conservative bounds.
Each score is a separate comparison. Selecting the best of three, prior target selection and
within-series time correlations are outside this correction. Exchangeability within a series
is an assumption. The fractions describe finite permutation draws.

### Synthetic defect test

Each cell counts **out of 31**. Recovery means the best trial equals the planted period.
The last column counts recoveries that also pass Holm at 5%. Null columns count false alarms.

| Defects | Score | Raw null | Holm null | Recovered | Recovered and passed Holm |
|---|---|---:|---:|---:|---:|
| 0% | BLS | 1 | 0 | 31 | 31 |
| 0% | Median | 3 | 0 | 31 | 31 |
| 0% | Huber | 1 | 0 | 31 | 31 |
| 10% | BLS | 29 | 18 | 15 | 15 |
| 10% | Median | 3 | 0 | 31 | 31 |
| 10% | Huber | 8 | 0 | 31 | 31 |
| 25% | BLS | 24 | 12 | 18 | 15 |
| 25% | Median | 3 | 0 | 27 | 0 |
| 25% | Huber | 3 | 0 | 31 | 31 |

Each pair shares 240 distinct random dates in 36,525 days, uniform integer noise from −277 to
277 millimagnitudes, defects and shuffles. Add 750 millimagnitudes inside a 730-day fold for
the injected member. Search 610 through 850 days every 10 days with half-width 33 days and
at least 12 in-core samples. For 24 or 60 defects, concentrate four +4.5-mag spikes on a
640-day decoy and scatter the remaining +0.8 to +1.8 mag defects without replacement.
This deliberate phase structure breaks exchangeability. The contaminated null counts measure
vulnerability to that attack. The median's breakdown point applies within a fold, and the
Huber result depends on this injection and clipping scale. Huber was added after seeing the
median's loss of power on these cases. It needs an independent test before drawing broader
conclusions.

[Synthetic trials](synthetic_trials.csv) give the exact p and Holm values, with one family per
score, contamination level and injection state. Replicate i uses Python seed 6200+i and C seed
7200+i, one shuffle stratum and 10,000 permutations, paired across conditions.

## Replay

On Linux with Python 3.12 or 3.14 and GCC including ASan and UBSan, run from the repository root.

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error studies/exact-box-robust-ephemeris/check.py
```

One local optimised run processed **3,237 target permutation scans/s** and **121,951 synthetic
scans/s** including setup. Each scan evaluates all three scores. There were 1,870,000 permutations
per build. The full comparison took 111 seconds with peak process RSS below 351 MiB on that run.
The small synthetic grid makes those scans much cheaper.

The [runner](check.py) builds both programs in a temporary directory, runs isolated Python tests
with default, optimised and warnings-as-errors settings for each build, then checks full
optimised and sanitised replays against one another and both saved files. Use `--write` to
regenerate them. CI runs `--build optimized` and `--build sanitized` in parallel against the
saved results. Only the standard libraries are needed. See the [project credits](../../README.md#credit-and-acknowledgements)
for DASCH, APASS and the sources of the modern timings.
