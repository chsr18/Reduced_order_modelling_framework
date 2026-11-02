"""Traceable RC inputs for ID2433, in kN/mm units.

Column detailing comes from the INPUT block of Mander_Columns in the existing
rowwise workbook, checked against Sinha (2019), Fig. 11d, printed p.55.
Derived Excel caches are not used for confinement. The polynomial strength
surface is the existing project's approximation to Mander's biaxial surface.
"""
from math import pi, sqrt
from pathlib import Path
import pandas as pd

DETAIL_XLSX = Path(__file__).with_name('mander_model_confined_concrete_rowwise.xlsx')


def mander_properties(bc, dc, spacing, tie_dia, legs_b, legs_d, fyh,
                      ast, sum_w2, fc, eps0, eps_su):
    """Mander rectangular confinement, followed by Priestley ultimate strain.

    Lengths mm, stresses kN/mm2. sum_w2 sums squared clear distances between
    supported longitudinal bars around all four faces. eps_su is an explicit
    assumption, not inferred from epscc. The model stops at this strain.
    """
    rho_cc = ast / (bc * dc)
    clear_spacing = spacing - tie_dia
    ke = ((1 - sum_w2 / (6 * bc * dc))
          * (1 - clear_spacing / (2 * bc))
          * (1 - clear_spacing / (2 * dc)) / (1 - rho_cc))
    if not 0 < ke <= 1:
        raise ValueError(f'Invalid confinement effectiveness {ke}')
    at = pi * tie_dia**2 / 4
    rho_b, rho_d = legs_b * at / (spacing * dc), legs_d * at / (spacing * bc)
    x, y = sorted((ke * rho_b * fyh / fc, ke * rho_d * fyh / fc))
    k = (1.0144 + 4.4217*x + 2.1082*y - 16.444*x*x + 12.134*x*y
         - 6.0664*y*y + 20.001*x**3 - 1.4179*x*x*y - 16.225*x*y*y
         + 7.4473*y**3)
    fcc = fc * k
    epscc = eps0 * (1 + 5 * (k - 1))
    epscu = 0.004 + 1.4 * (rho_b + rho_d) * fyh * eps_su / fcc
    if not (fcc > fc and epscu > epscc):
        raise ValueError('Invalid confined strength/strain ordering')
    return dict(fcc=fcc, epscc=epscc, epscu=epscu, ke=ke,
                rho_s=rho_b + rho_d, clear_tie_spacing=clear_spacing,
                eps_su=eps_su, strength_surface_x=x, strength_surface_y=y)


def columns(eps_su=0.10, detail_xlsx=DETAIL_XLSX):
    df = pd.read_excel(detail_xlsx, sheet_name='Mander_Columns', header=2)
    result = {}
    for _, r in df[df['eleTag'].notna()].iterrows():
        b, d, c, dt, s = [float(r[k])*1000 for k in
                           ('B breadth (m)', 'D depth (m)', 'cover (m)', 'dia tie (m)', 's (m)')]
        top = sum(([float(r[f'dia top-{i} (m)'])*1000] * int(r[f'n top-{i}'])
                   for i in (1, 2)), [])
        side = sum(([float(r[f'dia side-{i} (m)'])*1000] * int(r[f'n side-{i}'])
                    for i in (1, 2)), [])
        # Large corner bars, remaining bars on the breadth face in between.
        corner = float(r['dia corner (m)'])*1000
        top.remove(corner)
        top.remove(corner)
        top = [corner] + top + [corner]
        z_end = b/2 - c - dt - corner/2
        y_end = d/2 - c - dt - corner/2
        bars = []
        for j, db in enumerate(top):
            z = -z_end + 2*z_end*j/(len(top)-1)
            for sign in (-1, 1):
                bars.append((sign*(d/2-c-dt-db/2), z, pi*db*db/4))
        for j, db in enumerate(side):
            y = -y_end + 2*y_end*(j+1)/(len(side)+1)
            # Mirror the two faces to avoid a fictitious top/bottom asymmetry.
            bars.extend([(y, -b/2+c+dt+db/2, pi*db*db/4),
                         (-y, b/2-c-dt-db/2, pi*db*db/4)])
        bc, dc = b-2*c-dt, d-2*c-dt
        wb = [(2*z_end/(len(top)-1) - (a+b_)/2)
              for a, b_ in zip(top[:-1], top[1:])]
        depth_dias = [corner] + side + [corner]
        wd = [(2*y_end/(len(side)+1) - (a+b_)/2)
              for a, b_ in zip(depth_dias[:-1], depth_dias[1:])]
        if min(wb+wd) <= 0:
            raise ValueError('Overlapping longitudinal bars')
        ast = sum(a for _, _, a in bars)
        props = mander_properties(bc, dc, s, dt, int(r['legs para B']),
                                  int(r['legs para D']), float(r['fyh (MPa)'])/1000,
                                  ast, 2*sum(w*w for w in wb+wd),
                                  float(r["f'co (MPa)"])/1000, float(r['eps_co']), eps_su)
        result[int(r['secTag'])] = dict(kind='Column', b=b, d=d, cover=c,
            core_y=dc/2, core_z=bc/2, bars=bars, ast=ast,
            effective_depth=d-c-dt-sum(db**3 for db in top)/(2*sum(db**2 for db in top)),
            material=int(r['matTag']), element=int(r['eleTag']), **props)
    return result


# Sinha Fig.11d, printed p.55: counts and diameters, top then bottom.
# Workbook Sheet5 has incorrect bottom areas/counts for the exterior level-2
# beams. These explicit bar schedules also make clear-cover placement possible.
BEAM_BARS = {
    (1, False): ([(4,32),(2,20)], [(3,25),(2,16)]),
    (1, True):  ([(4,32),(1,20)], [(5,20),(1,16)]),
    (2, False): ([(2,32),(4,25)], [(5,20),(1,16)]),
    (2, True):  ([(4,32),(1,20)], [(5,20),(1,16)]),
    (3, False): ([(4,32)], [(2,25),(3,16)]),
    (3, True):  ([(4,32)], [(5,20)]),
    (4, False): ([(2,32),(2,25)], [(4,20),(1,16)]),
    (4, True):  ([(2,32),(3,20)], [(3,20),(2,16)]),
    (5, False): ([(4,25)], [(4,20),(2,16)]),
    (5, True):  ([(2,25),(3,20)], [(3,20),(1,16)]),
}


def beam(row):
    ele = int(row['eleTag'])
    level, bay = (ele//100)-201, ele % 100
    b, d, c, dt = float(row['b']), float(row['d']), float(row['Cover_depth']), 8.
    groups = BEAM_BARS[level, bay == 2]
    bars = []
    effective_depths = []
    for sign, group in zip((1,-1), groups):
        dias = sum(([db]*n for n,db in group), [])
        effective_depths.append(d-c-dt-sum(db**3 for db in dias)/(2*sum(db**2 for db in dias)))
        z_end = b/2-c-dt-max(dias)/2
        for j, db in enumerate(dias):
            bars.append((sign*(d/2-c-dt-db/2), -z_end+2*z_end*j/(len(dias)-1),
                         pi*db*db/4))
    return dict(kind='Beam', b=b, d=d, cover=c, bars=bars,
                ast=sum(a for _,_,a in bars), element=ele, material=1,
                effective_depth=min(effective_depths))
