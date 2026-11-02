# ID2433 pushover repair and verification

Validated on 3 October 2026 with OpenSees 3.7.1. Units: kN, mm, seconds.

The revised **flexural frame idealization** now traces a peak and a descending
branch with force equilibrium verified at every saved point. This establishes
numerical reliability for the stated assumptions. It does not establish the
building's real collapse capacity or validate omitted failure mechanisms.

## Results

| Case | Peak shear (kN) | Roof displacement at peak (mm) | Last admissible displacement (mm) | Termination |
|---|---:|---:|---:|---|
| Original executable model | 2412.10* | 212.12* | 212.12 | Numerical failure |
| Revised reference | 2044.47 | 244.00 | 356.50 | 20% loss from peak |
| Half displacement step | 2044.56 | 244.25 | 356.25 | 20% loss from peak |
| Double concrete fibre density | 2045.65 | 244.00 | 357.00 | 20% loss from peak |
| Force-residual tolerance 1e-6 | 2044.47 | 244.00 | 356.50 | 20% loss from peak |
| 0.75 times hinge length | 2059.21 | 239.25 | 328.25 | Core strain limit |
| 1.25 times hinge length | 2031.11 | 247.00 | 368.00 | 20% loss from peak |
| Uniform lateral distribution | 2321.19 | 219.00 | 288.00 | Core strain limit |
| Revised model with old 2*epscc limit | 2044.47 | 244.00 | 305.50 | Core strain limit |
| Revised model with eps_su = 0.05 | 2044.47 | 244.00 | 311.00 | Core strain limit |

*The original run was still gaining strength when it failed. Its maximum
recorded shear is **not an identified capacity peak**. Its original recovery
settings permitted relaxed displacement tolerances, unlike the revised runs.

The reference run used 713 increments of 0.5 mm with **zero failed attempts**.
It reached 1633.47 kN at 356.5 mm, about 1.774% roof drift. Maximum storey drift
was 5.438%, concentrated in storey 3. That concentration is visible in the
saved floor displacements. It should be assessed alongside the omitted shear
and bar-buckling mechanisms before interpreting the ultimate deformation.

Maximum horizontal reaction-versus-applied-load discrepancy was 0.000174 kN.
Maximum vertical discrepancy was 0.00000138 kN. Gravity load and base reaction
both equal 14936.15625 kN. The mass-derived seismic weight is separately
12918.95625 kN; these quantities are not interchanged.

Halving the step changed the peak by 0.00442%. Doubling the concrete fibres
changed it by 0.05796%; the largest curve difference over the common displacement
range was 0.17865% of reference peak shear. Tightening the residual tolerance
by 100 changed the curve by at most 0.0000254% of reference peak shear.

## What epscu = 2*epscc actually does

### Follow-up: is 356.5 mm too small?

A continuation with the **20% strength-loss stop disabled** and every structural
parameter unchanged reached 369.0 mm as its last admissible point. The next
converged point, 369.5 mm, exceeded the adopted core strain limit in column
30302 at its upper end. There were zero failed solver attempts. The common
portion of this run reproduces the reference curve within 1e-7 kN.

| Roof displacement | Roof drift | Storey 3 drift | Meaning |
|---|---:|---:|---|
| 244.0 mm | 1.214% | 1.608% | Peak base shear |
| 356.5 mm | 1.774% | 5.438% | Chosen 20% strength-loss endpoint |
| 369.0 mm | 1.836% | 5.903% | Last point below assumed core limit |

The original 800 mm target was not a predicted capacity. For this 20.1 m
building, 2%, 3% and 4% roof drift correspond to 402, 603 and 804 mm. The
predicted concentration of deformation in storey 3, and its sensitivity to
the physical assumptions described below, must be checked against the intended
benchmark before adopting the displacement capacity. An increase in roof
displacement alone would not establish model validity.

The continuation is saved in `outputs/pushover_validation/beyond_strength_loss/`,
including `endpoint_check.json` and `storey_drift_check.png`. It can be reproduced
with `run_pushover(output='outputs/pushover_validation/beyond_strength_loss',
strength_loss=None)` in the same Python environment.

### Concrete04 cutoff behaviour

In Concrete04, the compressive envelope up to the cutoff is

`sigma = fcc*x*r/(r - 1 + x**r)`, with `x = eps/epscc` and
`r = Ec/(Ec - fcc/epscc)` (compression magnitudes).

Changing epscu does **not** change this continuous post-peak slope. The
implementation sets stress and tangent to zero beyond epscu. The original
base exterior-column material still carries approximately 91% of its peak
stress at 2*epscc, so cutting it there creates a substantial discontinuity.
The spreadsheet's `fcu = 0.8*fcc` is not used by Concrete04 at all.

The original run's final most-compressed fibre strain was about 0.00816,
below the column cutoff strains. Thus the original failure cannot be attributed
solely to the 2*epscc rule. Element compatibility and the modelling defects
below also matter.

The revised core uses the existing project's Priestley-type relation:

`epscu = 0.004 + 1.4*rho_s*fyh*eps_su/fcc`

Here `rho_s` is the sum of the two transverse reinforcement ratios.
The existing rowwise workbook sets **eps_su = 0.10**. This is retained as an
explicit assumption, not presented as a measured steel property. The 0.05
case shows its effect on the admissible endpoint. The driver checks the
continuum core-edge strain and stops before placing an over-limit point on
the capacity curve. It does not claim a post-hoop-fracture response.

Source: [OpenSees Concrete04 implementation](https://github.com/OpenSees/OpenSees/blob/master/SRC/material/uniaxial/Concrete04.cpp),
`CompEnvelope`; [NCHRP Report 864 appendices](https://onlinepubs.trb.org/onlinepubs/nchrp/nchrp_rpt_864appendices.pdf),
confined-concrete strain calculations. The supplied Mander (1988) paper
describes hoop-fracture capacity through strain-energy balance; `2*epscc`
is not that calculation.

## Implemented corrections

1. **Cover material:** Concrete02IS, not Concrete04. The reference values are
   fc = 48.2 MPa, Ec = 29166.6 MPa, epsco = -0.002. Compression softens
   continuously to zero at -0.0035. Concrete tensile strength is zero in this
   idealization. No permanent 20% cover residual is credited. The source's
   ultimate strain is used as the chosen unconfined endpoint; the complete
   post-peak envelope has not been calibrated to a concrete compression test.
   Concrete01 cannot independently preserve both Ec and epsco because its
   initial stiffness is fixed by 2*fc/epsco. See
   [Concrete02IS documentation](https://opensees.github.io/OpenSeesDocumentation/user/manual/material/uniaxialMaterials/Concrete02IS.html).
2. **Reinforcement:** column bar counts and diameters come from the input
   block of `mander_model_confined_concrete_rowwise.xlsx`, checked against
   Sinha (2019), Fig. 11d, printed p.55 (PDF page 66). The old workbook still
   over-counts side steel in 16 column elements, including the inner level-2
   sections. Each side's bars are now assigned once. The live-domain audit
   checks total area against the independent full-section bar schedules.
   Beam schedules also follow Fig.11d; this corrects exterior level-2 bottom
   reinforcement and the level-4 centre-beam bar counts.
3. **Cover geometry:** 40 mm for columns and 25 mm for beams are clear cover
   to transverse steel. The core boundary is the hoop centreline. Longitudinal
   bar centres include tie diameter and half the relevant bar diameter.
   Column ties are 10 mm and beam stirrups 8 mm, as shown in the reference.
4. **Confinement:** Python recomputes the properties from the rowwise workbook's
   raw detailing, using clear tie spacing `s - diameter = 90 mm`, rather than
   the old manually specified 80 mm. Bar clear spacings and actual steel totals
   feed the Mander effectiveness factor. The existing project's polynomial
   approximation to the biaxial strength surface is retained and disclosed.
5. **Softening length:** HingeRadau force-based integration gives end softening
   a prescribed characteristic length. The adopted empirical rule is
   `Lp = 0.5*d_effective + 0.05*(L/2)`, with a mid-member inflection-point
   assumption. Reference hinge lengths range from 316.9 to 557.9 mm. The
   +/-25% cases test this modelling choice; the length was not fitted to a
   desired capacity curve. Nonlinear fibre sections also occupy the interior
   integration points. See [HingeRadau](https://opensees.github.io/OpenSeesDocumentation/user/manual/model/beamIntegrations/HingeRadau.html)
   and [PCI Journal, September-October 2021, Table 6](https://www.pci.org/PCI_Docs/Publications/PCI%20Journal/2021/September-October/21-0004_Kurama_SO21.pdf)
   for the integration and Mattock length expression respectively.
6. **Solver and reporting:** displacement control, Newton with algorithm/step
   recovery, unchanged force-residual tolerance, explicit gravity and lateral
   equilibrium checks. Numerical failure, core limit, drift limit and strength
   loss have separate statuses. Failed points are never appended to the
   capacity curve. No smoothing, hand-drawn backbone, artificial stabilizing
   spring or material-strength increase is used.
7. **Shared model:** `geometry.py`, `pushover_ID2433.py` and `nltaID2433.py`
   now actually use `model_builder.py`. Time-history analysis has not been
   revalidated in this task. The legacy moment-curvature and `geometry_psb.py`
   scripts remain separate historical definitions, not this verified model.

The original Excel workbooks have **not been edited**. `DEFAULT_XLSX` supplies
nodes, connectivity, loads, masses, geometry checks and fibre counts from the
original workbook. `rc_section_data.DETAIL_XLSX` supplies reviewed column
detailing from the existing rowwise workbook. Material strengths and ultimate
strains are calculated in Python, so editing the original Sheet2 fcc/epscu
cells does not override this formulation. Beam bar schedules are explicitly
transcribed in `rc_section_data.py` with their source identified.

## Remaining physical assumptions

- This is a 2D axial-flexural fibre model, with column P-Delta, rigid horizontal
  floor constraints, fixed supports and the supplied nodal gravity/mass model.
  Beam concrete remains unconfined: the full directional hoop layout required
  to calculate beam-core confinement has not been established. This assumption
  can bias beam ductility and does not establish a conservative bound on every
  system response quantity.
- Steel01 retains the supplied 0.001 hardening ratio. Bar buckling, fracture,
  bond slip, joint shear, member shear failure, and cyclic deterioration are
  not included. The reference terminal maximum steel-strain magnitude is
  0.04653; therefore omission of these mechanisms is relevant to ultimate
  deformation, even though the numerical checks pass.
- Fibre patches use gross concrete plus added steel, the project's existing
  convention. Concrete displaced by reinforcement is not subtracted.
  Longitudinal bars are distributed evenly on each face; mixed side-bar
  diameters are mirrored across faces in the 2D idealization.
- The computed gravity-state first period is 1.5724 s. Sinha's source analytical
  period is 1.84 s. No stiffness multiplier was fitted to force agreement;
  differences in idealization and cracking must be reconciled for calibration.
- A 20% strength-loss point is a stated capacity-curve endpoint, not proof of
  dynamic collapse. Confirmation of transverse-steel strain capacity, hinge
  length, and the omitted mechanisms is needed before assigning a building
  collapse capacity or using this as a calibrated high-fidelity benchmark.

## Reproduce and inspect

In a Python environment containing OpenSeesPy, NumPy, pandas, openpyxl and
Matplotlib, run from the project directory:

```text
python verify_pushover_model.py
python pushover_ID2433.py
python pushover_ID2433.py --step 0.25 --output outputs/pushover_validation/half_step
python pushover_ID2433.py --fiber-scale 2 --output outputs/pushover_validation/fine_fibers
python pushover_ID2433.py --tolerance 1e-6 --output outputs/pushover_validation/tight_tolerance
python pushover_ID2433.py --hinge-scale 0.75 --output outputs/pushover_validation/hinge_short
python pushover_ID2433.py --hinge-scale 1.25 --output outputs/pushover_validation/hinge_long
python pushover_ID2433.py --pattern uniform --output outputs/pushover_validation/uniform
python pushover_ID2433.py --core-limit legacy --output outputs/pushover_validation/legacy_cutoff
python pushover_ID2433.py --eps-su 0.05 --output outputs/pushover_validation/eps_su_005
python verify_pushover_results.py
```

For this machine, `python` was not on PATH. The working combination was
`C:/ProgramData/anaconda3/python.exe` for NumPy/pandas/Matplotlib, plus the
already installed OpenSeesPy in the user Anaconda site-packages. No packages
were installed. The equivalent PowerShell invocation is:

```powershell
& 'C:/ProgramData/anaconda3/python.exe' -c "import sys,runpy; sys.path.append('C:/Users/chsr1/anaconda3/Lib/site-packages'); runpy.run_path('pushover_ID2433.py',run_name='__main__')"
```

`outputs/pushover_validation/reference/` is the final reference result.
Each case contains the accepted curve and floor displacements, attempted
increments, material inputs, section states, convergence log and JSON summary.
For a core-limit case, `termination` records the first over-limit equilibrium
separately; the curve ends at the preceding admissible point. Terminal section
states belong to that terminal domain, not necessarily the curve's final row.

`model_checks.json` verifies the live sections and materials.
`validation.json` verifies numerical sensitivity and saved equilibrium.
`pushover_comparison.png` and `concrete_envelopes.png` show the results.
The material plot explicitly displays Concrete04's cutoff; it does not imply
that a physical post-fracture branch was validated.

The `baseline/` directory contains the completed original run. `hinge/` is an
exploratory run before effective-depth refinement. The `default/` directory
and `revised_run.log` are an interrupted Lobatto diagnostic with repeated
element compatibility failures and are not final capacity results. Original
Python files are preserved under `tmp/pushover_audit/before/`.
