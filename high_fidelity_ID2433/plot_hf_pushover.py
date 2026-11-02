# -*- coding: utf-8 -*-
"""Plot the ID2433 high-fidelity pushover and show why its roof drift is small.

Produces a four-panel figure:
  (a) base shear vs roof drift, high fidelity against the intermediate
      fidelity concentrated-plasticity envelope;
  (b) storey drift profile at increasing roof drift, showing storey 3 taking
      the deformation;
  (c) maximum storey drift vs roof drift against the uniform-drift line;
  (d) floor displacements vs roof drift, showing storeys 1 and 2 unloading.

    python plot_hf_pushover.py
"""
import pathlib

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

HF_REF = 'outputs/pushover_validation/reference/pushover_results.csv'
HF_EXT = 'outputs/max_drift/0.25/pushover_results.csv'
IF_CSV = ('../intermidiate_fidelity_ID2433_lumped_plasticity/backbone_extraction_labeled/'
          'all_accepted_roof.csv')
OUT = pathlib.Path('outputs/hf_pushover_summary.png')

ROOF_H = 20100.0                              # mm, roof above the fixed base
STOREY_H = [4500., 3900., 3900., 3900., 3900.]   # mm, storey 1 to 5


def storey_drifts(df):
    """Storey drift ratios at every recorded step of a pushover run.

    PURPOSE:     Convert the recorded absolute floor displacements into the
                 five storey drift ratios, which is what reveals whether the
                 deformation is spread or concentrated.
    INPUTS:      df - DataFrame with columns floor_1_disp_mm .. floor_5_disp_mm
                 (absolute lateral displacement of each floor, mm) and
                 roof_disp_mm.
    PROCESS:     Storey 1 drift is floor_1 / 4500; storey k drift is
                 (floor_k - floor_{k-1}) / 3900 for k = 2..5.
    OUTPUTS:     DataFrame with columns 'storey_1'..'storey_5', dimensionless
                 drift ratios, same row index as the input.
    ASSUMPTIONS: Floor displacements are measured from the gravity-equilibrium
                 state, and storey heights are the constants above.
    """
    out = pd.DataFrame(index=df.index)
    prev = 0.0
    # INPUT:      df floor displacement columns, mm, one column per floor
    # OPERATION:  take one storey's relative displacement and divide by its height
    # OUTPUT:     out['storey_k'] - drift ratio for that storey, dimensionless
    # STOPS WHEN: all five storeys have been converted
    for k in range(1, 6):
        cur = df['floor_{}_disp_mm'.format(k)]
        out['storey_{}'.format(k)] = (cur - prev) / STOREY_H[k - 1]  # main update: drift
        prev = cur
    return out


def if_envelope(path):
    """Positive-push base shear envelope of the intermediate-fidelity model.

    PURPOSE:     Reduce the IF model's cyclic roof response to a monotonic
                 envelope that can be drawn against the HF pushover.
    INPUTS:      path - str, CSV with columns roof_drift (dimensionless, signed)
                 and base_shear (kN, signed).
    PROCESS:     Keeps the main cyclic stage only, then walks the record and
                 retains a point only when it sets a new maximum positive roof
                 drift. That is the first-excursion outward path, which is the
                 monotonic backbone; binning over all cycles instead would pick
                 up reversal points and give a spurious shear at zero drift.
    OUTPUTS:     DataFrame with columns roof_drift (dimensionless) and
                 base_shear (kN), sorted by drift, positive push only.
    ASSUMPTIONS: The first outward excursion is undegraded, so this is the
                 monotonic envelope rather than a cycled one.
    """
    d = pd.read_csv(path, low_memory=False)
    d = d[(d['loading_stage'] == 'main_cyclic') & (d['roof_drift'] >= 0)]
    d = d.sort_values('step_index')
    # INPUT:      d - IF roof record, roof_drift dimensionless, base_shear kN,
    #             ordered by step_index
    # OPERATION:  keep one row only if its drift exceeds every drift so far
    # OUTPUT:     keep - boolean mask selecting the first-excursion outward path
    # STOPS WHEN: the record is exhausted
    keep, best = [], -1.0
    for v in d['roof_drift'].to_numpy():
        new = v > best
        keep.append(new)
        if new:
            best = v  # main update: running maximum roof drift
    return d[keep][['roof_drift', 'base_shear']]


def main():
    """Build and save the four-panel high-fidelity pushover figure.

    PURPOSE:     Produce one figure that answers why the HF roof drift capacity
                 is about 1.8-2.4% while the IF model runs past 4%.
    INPUTS:      none; file paths are module constants.
    PROCESS:     Reads the reference and extended HF runs and the IF envelope,
                 derives storey drifts, and draws the four panels described in
                 the module docstring.
    OUTPUTS:     None; writes a PNG to outputs/hf_pushover_summary.png and
                 prints the path.
    ASSUMPTIONS: Both HF runs exist on disk; run pushover_ID2433.py and the
                 max_drift sweep first if they do not.
    """
    ref, ext = pd.read_csv(HF_REF), pd.read_csv(HF_EXT)
    ref_d, ext_d = storey_drifts(ref), storey_drifts(ext)
    env = if_envelope(IF_CSV)

    fig, ax = plt.subplots(2, 2, figsize=(13, 9.5))
    peak = ref['base_shear_kN'].max()

    # ---- (a) capacity curves -------------------------------------------
    a = ax[0, 0]
    a.plot(100 * ext['roof_disp_mm'] / ROOF_H, ext['base_shear_kN'],
           color='#B04A2F', lw=2, label='High fidelity (fibre), core limit relaxed')
    a.plot(100 * ref['roof_disp_mm'] / ROOF_H, ref['base_shear_kN'],
           color='#1F4E79', lw=2.6, label='High fidelity (fibre), reference')
    a.plot(100 * env['roof_drift'], env['base_shear'],
           color='#2E7D32', lw=2, ls='--', label='Intermediate fidelity (IMK springs)')
    a.axhline(0.8 * peak, color='grey', lw=1, ls=':')
    a.text(3.0, 0.8 * peak, ' 80% of HF peak (reporting stop)', va='bottom',
           ha='right', fontsize=8, color='grey')
    a.plot(100 * 244 / ROOF_H, peak, 'o', color='#1F4E79', ms=7)
    a.annotate('HF peak 2044 kN\nat 1.21%', (100 * 244 / ROOF_H, peak),
               textcoords='offset points', xytext=(12, -6), fontsize=8, color='#1F4E79')
    a.set(xlabel='Roof drift (%)', ylabel='Base shear (kN)',
          title='(a) Capacity curves - peaks agree to 4.5%, post-peak does not',
          xlim=(0, 4.3), ylim=(0, 2300))
    a.grid(alpha=.25); a.legend(fontsize=8, loc='lower left')

    # ---- (b) storey drift profiles --------------------------------------
    b = ax[0, 1]
    # INPUT:      ext, ext_d - extended HF run and its storey drifts
    # OPERATION:  draw the five storey drifts at one chosen roof drift level
    # OUTPUT:     one profile line per level on panel (b)
    # STOPS WHEN: every requested roof drift level has been drawn
    for target_pct, colour in [(0.6, '#BBDEFB'), (1.21, '#64B5F6'),
                               (1.5, '#1E88E5'), (1.84, '#B04A2F'), (2.41, '#7B1FA2')]:
        i = (100 * ext['roof_disp_mm'] / ROOF_H - target_pct).abs().idxmin()
        prof = [100 * ext_d.loc[i, 'storey_{}'.format(k)] for k in range(1, 6)]
        b.plot(prof, range(1, 6), 'o-', color=colour, lw=2,
               label='roof drift {:.2f}%'.format(target_pct))  # main update: one profile
    b.set(xlabel='Storey drift (%)', ylabel='Storey',
          title='(b) All the deformation goes into storey 3', yticks=range(1, 6))
    b.grid(alpha=.25); b.legend(fontsize=8)

    # ---- (c) localisation ------------------------------------------------
    c = ax[1, 0]
    rx = 100 * ext['roof_disp_mm'] / ROOF_H
    c.plot(rx, 100 * ext_d.max(axis=1), color='#B04A2F', lw=2,
           label='Maximum storey drift (HF)')
    c.plot(rx, 100 * ext_d['storey_3'], color='#7B1FA2', lw=1.4, ls='--',
           label='Storey 3 drift (HF)')
    c.plot([0, 4.3], [0, 4.3], color='grey', lw=1, ls=':',
           label='Uniform drift (no localisation)')
    c.axhline(10, color='k', lw=1, ls='-.')
    c.text(4.2, 10.3, 'analysis stop: 10% storey drift', fontsize=8, ha='right')
    c.set(xlabel='Roof drift (%)', ylabel='Storey drift (%)',
          title='(c) Roof drift stops being meaningful once storey 3 runs away',
          xlim=(0, 4.3), ylim=(0, 12))
    c.grid(alpha=.25); c.legend(fontsize=8, loc='center left')

    # ---- (d) floor displacements ----------------------------------------
    d_ax = ax[1, 1]
    # INPUT:      ext - extended HF run, absolute floor displacements in mm
    # OPERATION:  plot one floor's displacement against roof drift
    # OUTPUT:     one line per floor on panel (d)
    # STOPS WHEN: all five floors have been drawn
    for k in range(1, 6):
        d_ax.plot(rx, ext['floor_{}_disp_mm'.format(k)], lw=1.8,
                  label='Floor {}'.format(k))  # main update: one floor trace
    d_ax.axvline(100 * 244 / ROOF_H, color='grey', lw=1, ls=':')
    d_ax.text(100 * 244 / ROOF_H, 20, ' peak', fontsize=8, color='grey')
    d_ax.set(xlabel='Roof drift (%)', ylabel='Floor displacement (mm)',
             title='(d) Floors 1 and 2 unload after the peak', xlim=(0, 2.6))
    d_ax.grid(alpha=.25); d_ax.legend(fontsize=8, loc='upper left')

    fig.suptitle('ID2433 high-fidelity pushover: roof drift is limited by '
                 'storey-3 localisation, not by material capacity', fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=170)
    plt.close(fig)
    print('written:', OUT)


if __name__ == '__main__':
    main()
