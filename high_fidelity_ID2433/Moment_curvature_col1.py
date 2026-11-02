# -*- coding: utf-8 -*-
"""
Created on Fri Nov 21 03:30:05 2025

@author: chsr1
"""

import openseespy.opensees as op
import matplotlib.pyplot as plt
op.wipe()
op.model('basic','-ndm',2,'-ndf',3)
# defien materials for the section
#cover mat 
op.uniaxialMaterial('Concrete01',1, -0.0482, -0.003306 , -0.00964, -0.033)
#core mat
op.uniaxialMaterial('Concrete01',2, 0.07440	,0.07000,	0.05952,	0.14)
# steel mat
op.uniaxialMaterial('Steel01',3, 0.600, 2e2  , 0.003)
b=500
d=500
corematTag=2
secTag=1
op.section('Fiber',secTag)
op.patch('rect',corematTag,10,1,-((b/2) - 40), -((d/2)-40),((b/2) - 40), ((d/2)-40) )
# defining cover concrete
op.patch('rect',1, 10, 1, -b/2, d/2-40, b/2, d/2)
op.patch('rect',1, 10, 1, -b/2, -d/2, b/2, -d/2+40 )
op.patch('rect',1, 2 ,1 ,-b/2 , 40-d/2, 40-(b/2) , (d/2)-40)
op.patch('rect',1, 2 , 1, b/2-40 ,40- d/2, b/2, -d/2-40 )

#defining steel fibres
#for top bars
A_top  = 741.04
A_side = 678.24

top_bars= 5
side_bars = 3
op.layer('straight',2,top_bars,A_top,(-b/2)+40, (d/2)-40, (b/2)-40, (d/2)-40)
#for bottom bars
op.layer('straight',2, top_bars, A_top,(-b/2)+40, (-d/2)+40, (b/2)-40, (-d/2)+40 )
# for side bars
op.layer('straight',2, side_bars, A_side, (-b/2)+40, (d/2)-100, (-b/2)+40, (-d/2)+100)

op.layer('straight',2,side_bars,A_side, (b/2)-40, (d/2)-100, (b/2)+40, (-d/2)+100)

epsy = 0.600/2e2 #(fy/E)
Ky = epsy/(0.7*(d-40))
print("Estimated yield curvature: ", Ky)
def MomentCurvature(secTag, axialLoad, maxK, numIncr=200):

    op.wipeAnalysis()

    # Nodes
    op.node(1, 0.0, 0.0)
    op.node(2, 0.0, 0.0)

    # Boundary conditions
    op.fix(1, 1,1,1)
    op.fix(2, 0,1,0)

    # Apply section
    op.element('zeroLengthSection', 1, 1, 2, secTag)

    # Axial load
    op.timeSeries('Constant', 1)
    op.pattern('Plain',1,1)
    op.load(2, axialLoad, 0,0)

    # Apply axial load
    op.system('SparseGeneral')
    op.numberer('Plain')
    op.constraints('Plain')
    op.algorithm('Newton')
    op.integrator('LoadControl', 0)
    op.analysis('Static')
    op.analyze(1)

    # Apply moment
    op.timeSeries('Linear',2)
    op.pattern('Plain',2,2)
    op.load(2,0,0,1.0)

    dK = maxK/numIncr
    op.integrator('DisplacementControl',2,3,dK)

    # Store results
    curv = []
    moment = []

    for i in range(numIncr):
        ok = op.analyze(1)
        if ok != 0:
            break

        curv.append(op.nodeDisp(2,3))
        moment.append(op.getTime())

    return curv, moment

# RUN ANALYSIS

P = -959
mu = 15
epsy = 0.600/2e2 #(fy/E)
Ky = epsy/(0.7*(d-40))
maxK = Ky*mu

curv, moment = MomentCurvature(secTag, P, maxK, 200)
from openpyxl import Workbook

wb = Workbook()
ws = wb.active
ws.title = "MomentCurvature"

ws.append(["Curvature (1/mm)", "Moment (kN-m)"])
for c, m in zip(curv, moment):
    ws.append([c, m])

wb.save("moment_curvature4.xlsx")
print("Excel file saved as moment_curvature2.xlsx")

# PLOT RESULT


plt.plot(curv, moment ,linewidth=2)
plt.xlabel("Curvature ϕ (1/mm)")
plt.ylabel("Moment M (kN-mm)")
plt.title("Moment–Curvature Response")
plt.grid(True)
plt.show()