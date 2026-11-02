# -*- coding: utf-8 -*-
"""
Created on Wed Jul  8 00:30:13 2026

@author: chsr1
"""

# -*- coding: utf-8 -*-
"""
Created on Tue May 19 11:25:11 2026

@author: chsr1
"""

# -*- coding: utf-8 -*-
"""
Created on Sun May 17 22:21:45 2026

@author: chsr1
"""


import openseespy.opensees as op
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np
import os, sys, json
import math
from pathlib import Path
SOURCE_MODEL_DIR = (
    Path(__file__).resolve().parents[2] / "intermidiate_fidelity_ID2433_lumped_plasticity"
)
if str(SOURCE_MODEL_DIR) not in sys.path:
    sys.path.insert(0, str(SOURCE_MODEL_DIR))
from functionsandvariables_ID2433 import CreateIbarraMaterial
from functionsandvariables_ID2433 import rotSpring2D
import sys

# Keep this labeled analysis run and all of its results separate from the
# original backbone-extraction outputs.
OUTPUT_DIR = (
    Path(__file__).resolve().parent.parent / "results"
    / "backbone_extraction_full_resolution_run"
)
# Optional isolated cyclic comparison; historical extraction defaults remain.
OUTPUT_DIR = Path(os.environ.get("ID2433_CYCLIC_OUTPUT", str(OUTPUT_DIR)))
CYCLES_PER_LEVEL = int(os.environ.get("ID2433_CYCLES_PER_LEVEL", "3"))
if CYCLES_PER_LEVEL < 1:
    raise ValueError("CYCLES_PER_LEVEL must be positive")
GRAVITY_RECORDER_DIR = OUTPUT_DIR / "recorder_results" / "gravity"
CYCLIC_RESULTS_DIR = OUTPUT_DIR / "cyclic_pushover"
STORY_RESULTS_DIR = OUTPUT_DIR / "story_force_displacement"
BACKBONE_DATA_DIR = OUTPUT_DIR / "backbone_data"
BACKBONE_CURVES_DIR = OUTPUT_DIR / "backbone_curves"

# CSV exports are compact, but all analysis points remain in memory for the
# figures and for the unchanged backbone calculation.
RECORDER_INTERVAL_MM = 10.0
ROOF_RECORD_GRID_ORIGIN_MM = 3.0
STORY_RECORD_GRID_ORIGIN_MM = 0.0

for directory in [
    GRAVITY_RECORDER_DIR,
    CYCLIC_RESULTS_DIR,
    STORY_RESULTS_DIR,
    BACKBONE_DATA_DIR,
    BACKBONE_CURVES_DIR,
]:
    directory.mkdir(parents=True, exist_ok=True)

op.wipe()
op.model('basic', '-ndm', 2, '-ndf', 3)
# c = 1.0
# resStrRatio = 0.05 
# stiffFactor1 = 11.0 
# stiffFactor2 = 1.1 
# periodForRayleighDamping_1 = 1.84
# periodForRayleighDamping_2 = 0.34
# # creating a function for ibbara material
# #def CreateIbarraMaterial(matTag, EIeff, myPos, myNeg, mcOverMy,thetaCapPos, thetaCapNeg, thetaPC,lambda_, eleLength):
# #CreateIbarraMaterial(305011, 37217762847.0317, 371104.8059, -371104.8059, 1.196578593, 0.052593372, -0.052593372, 0.1, 93.41280112,  3150)
# #uniaxialMaterial IMKPeakOriented $Mat_Tag $Ke $dp_pos $dpc_pos $du_pos $Fy_pos $FmaxFy_pos $FresFy_pos $dp_neg $dpc_neg $du_neg $Fy_neg $FmaxFy_neg $FresFy_neg $Lamda_S $Lamda_C $Lamda_A $Lamda_K $c_S $c_C $c_A $c_K $D_pos $D_neg

# def CreateIbarraMaterial( matTag , EIeff , myPos, myNeg, mcOverMy, thetaCapPos, thetaCapNeg , thetaPC, lambda_, eleLength):
   
#     K0 =stiffFactor1 * ((6 * EIeff) / eleLength)
#     # print(f" elastic stiffness : ID = {K0}")
    
#     thetaPpos = thetaCapPos
#     thetaPneg = thetaCapNeg
#     thetaPCpos = thetaPC
#     thetaPCneg = thetaPC
#     thetaUpos =  thetaPpos + thetaPCpos  + myPos/K0
#     thetaUneg =  thetaPCneg + thetaPneg + myNeg/ K0
#     # residual strength
#     ResPos = resStrRatio 
#     ResNeg = resStrRatio
    
#     # deterioration paramters
#     Lamda_S = lambda_ * stiffFactor1
#     Lamda_C = lambda_ * stiffFactor1
#     Lamda_A = 0.0
#     Lamda_K = 0.0
#     op.uniaxialMaterial('IMKPeakOriented',matTag, K0, thetaPpos, thetaPCpos, thetaUpos, myPos, mcOverMy,ResPos,thetaPneg ,thetaPCneg ,thetaUneg,  myNeg, mcOverMy,ResNeg , Lamda_S, Lamda_C, Lamda_A, Lamda_K, c, c, c, c, 1,1)
#     # print(f" elastic stiffness : ID = {matTag}")
# def rotSpring2D(eleID, nodeR, nodeC, matID):
    
#     # Create zeroLength rotational spring (DOF 3 in 2D)
#     op.element('zeroLength', eleID, nodeR, nodeC, '-mat', matID, '-dir', 6)
#     op.equalDOF(nodeR, nodeC, 1, 2)    

# =============================================================================
# # 1. SHEAR PANEL MATERIAL & DUMMY MATERIAL
# =============================================================================
# Define the dummy material for unconnected Joint2D faces
E_elasticTestMaterial = 1700.0 * 29000.0 * 6.895 * 1e-3 
op.uniaxialMaterial('Elastic', 49999, E_elasticTestMaterial) 

# Define Joint Shear Panel Materials (Elastic matTag Force-Defo_Slope)    
op.uniaxialMaterial('Elastic', 40601, 494573174.881635)
op.uniaxialMaterial('Elastic', 40602, 1009333009.96252)
op.uniaxialMaterial('Elastic', 40603, 1009333009.96252)
op.uniaxialMaterial('Elastic', 40604, 494573174.881635)

op.uniaxialMaterial('Elastic', 40501, 494573174.881635)
op.uniaxialMaterial('Elastic', 40502, 1009333009.96252)
op.uniaxialMaterial('Elastic', 40503, 1009333009.96252)
op.uniaxialMaterial('Elastic', 40504, 494573174.881635)

op.uniaxialMaterial('Elastic', 40401, 710570439.013614)
op.uniaxialMaterial('Elastic', 40402, 1343422236.26011)
op.uniaxialMaterial('Elastic', 40403, 1343422236.26011)
op.uniaxialMaterial('Elastic', 40404, 710570439.013614)

op.uniaxialMaterial('Elastic', 40301, 710570439.013614)
op.uniaxialMaterial('Elastic', 40302, 1343422236.26011)
op.uniaxialMaterial('Elastic', 40303, 1343422236.26011)
op.uniaxialMaterial('Elastic', 40304, 710570439.013614)

op.uniaxialMaterial('Elastic', 40201, 710570439.013614)
op.uniaxialMaterial('Elastic', 40202, 1343422236.26011)
op.uniaxialMaterial('Elastic', 40203, 1343422236.26011)
op.uniaxialMaterial('Elastic', 40204, 710570439.013614)


# =============================================================================
# # 2a. IBARRA-MEDINA-KRAWINKLER MATERIAL FOR COLUMN JOINTS
# =============================================================================

# def CreateIbarraMaterial(matTag, EIeff, myPos, myNeg, mcOverMy,thetaCapPos, thetaCapNeg, thetaPC,lambda_, eleLength):

CreateIbarraMaterial(305011, 37217762847.0317, 371104.8059, -371104.8059, 1.196578593, 0.052593372, -0.052593372, 0.1, 93.41280112,  3150)
CreateIbarraMaterial(305021, 53168232638.6167, 393782.1289, -393782.1289, 1.193206938, 0.046232071, -0.046232071, 0.1, 90.49770495, 3150)
CreateIbarraMaterial(305031, 53168232638.6167, 393782.1289, -393782.1289, 1.193206938, 0.046232071, -0.046232071, 0.1, 90.49770495,  3150)
CreateIbarraMaterial(305041, 37217762847.0317, 371104.8059, -371104.8059, 1.196578593, 0.052593372, -0.052593372, 0.1, 93.41280112, 3150)

CreateIbarraMaterial(304011, 41061642499.9662, 576377.0856, -576377.0856, 1.187884665, 0.061925422, -0.061925422, 0.1, 85.60448691, 3150)
CreateIbarraMaterial(304021, 65868949485.9756, 680006.2789, -680006.2789, 1.181199781, 0.043530877, -0.043530877, 0.1, 80.5856235, 3150)
CreateIbarraMaterial(304031, 65868949485.9756, 680006.2789, -680006.2789, 1.181199781, 0.043530877, -0.043530877, 0.1, 80.5856235,  3150)
CreateIbarraMaterial(304041, 41061642499.9662, 576377.0856, -576377.0856, 1.187884665, 0.061925422, -0.061925422, 0.1, 85.60448691,  3150)

CreateIbarraMaterial(303011, 62190474059.6229, 731610.5922, -731610.5922, 1.184484957, 0.054926256, -0.054926256, 0.1, 87.48919922,  3150)
CreateIbarraMaterial(303021, 99851383694.0453, 964490.5587, -964490.5587, 1.175438672, 0.03891796, -0.03891796, 0.08686525, 80.4620467,   3150)
CreateIbarraMaterial(303031, 99851383694.0453, 964490.5587, -964490.5587, 1.175438672, 0.03891796, -0.03891796, 0.08686525, 80.4620467,  3150)
CreateIbarraMaterial(303041, 62190474059.6229, 731610.5922, -731610.5922, 1.184484957, 0.054926256, -0.054926256, 0.1, 87.48919922,  3150)

CreateIbarraMaterial(302011, 70147058845.8725, 1003991.319, -1003991.319, 1.177576829, 0.052950958, -0.052950958, 0.1, 81.9242621,  3150)
CreateIbarraMaterial(302021, 115562322767.062, 1376894.732, -1376894.732, 1.16560648, 0.039932316, -0.039932316, 0.067624152, 73.03929993, 3150)
CreateIbarraMaterial(302031, 115562322767.062, 1376894.732, -1376894.732, 1.16560648, 0.039932316, -0.039932316, 0.067624152, 73.03929993, 3150)
CreateIbarraMaterial(302041, 70147058845.8725, 1003991.319, -1003991.319, 1.177576829, 0.052950958, -0.052950958, 0.1, 81.9242621,  3150)

CreateIbarraMaterial(301011, 86105875374.3046, 1128690.757, -1128690.757, 1.170655948, 0.049606906, -0.049606906, 0.1, 76.67425202,  3750)
CreateIbarraMaterial(301021, 142276330485.58, 1648893.493, -1648893.493, 1.155804162, 0.040752792, -0.040752792, 0.052574, 66.20095408, 3750)
CreateIbarraMaterial(301031, 142276330485.58, 1648893.493, -1648893.493, 1.155804162, 0.040752792, -0.040752792, 0.052574, 66.20095408, 3750)
CreateIbarraMaterial(301041, 86105875374.3046, 1128690.757, -1128690.757, 1.170655948, 0.049606906, -0.049606906, 0.1, 76.67425202,  3750)

# 2b. IBARRA-MEDINA-KRAWINKLER MATERIAL FOR BEAM JOINTS

CreateIbarraMaterial(206011, 181288482374.072, 654387.4301, -765798.1024, 1.205336151, 0.037867805, -0.03648502, 0.1, 104.5481997, 7700)
CreateIbarraMaterial(206012, 181288482374.072, 765798.1024, -654387.4301, 1.205336151, 0.03648502, -0.037867805, 0.1, 104.5481997, 7700)
CreateIbarraMaterial(206021, 181288482374.072, 455423.5294, -748700.2319, 1.205336151, 0.038693624, -0.033969522, 0.1, 104.5481997,7700)
CreateIbarraMaterial(206022, 181288482374.072, 748700.2319, -455423.5294, 1.205336151, 0.033969522, -0.038693624, 0.1, 104.5481997,7700)
CreateIbarraMaterial(206031, 181288482374.072, 654387.4301, -765798.1024, 1.205336151, 0.037867805, -0.03648502, 0.1, 104.5481997, 7700)
CreateIbarraMaterial(206032, 181288482374.072, 765798.1024, -654387.4301, 1.205336151, 0.03648502, -0.037867805, 0.1, 104.5481997, 7700)

CreateIbarraMaterial(205011, 181288482374.072, 578459.0685, -992765.1354, 1.205336151, 0.048163236, -0.042120263, 0.1, 113.2183524, 7700)
CreateIbarraMaterial(205012, 181288482374.072, 992765.1354, -578459.0685, 1.205336151, 0.042120263, -0.048163236, 0.1, 113.2183524, 7700)
CreateIbarraMaterial(205021, 181288482374.072, 534524.2999, -977558.8734, 1.205336151, 0.040424917, -0.035308042, 0.1, 104.2925995, 7700)
CreateIbarraMaterial(205022, 181288482374.072, 977558.8734, -534524.2999, 1.205336151, 0.035308042, -0.040424917, 0.1, 104.2925995, 7700)
CreateIbarraMaterial(205031, 181288482374.072, 578459.0685, -992765.1354, 1.205336151, 0.048163236, -0.042120263, 0.1, 113.2183524, 7700)
CreateIbarraMaterial(205032, 181288482374.072, 992765.1354, -578459.0685, 1.205336151, 0.042120263, -0.048163236, 0.1, 113.2183524, 7700)

CreateIbarraMaterial(204011, 180058017561.578, 625653.9075, -1223424.644, 1.205336151, 0.056177537, -0.048009832, 0.1, 113.2183524, 7650)
CreateIbarraMaterial(204012, 180058017561.578, 1223424.644, -625653.9075, 1.205336151, 0.048009832, -0.056177537, 0.1, 113.2183524, 7650)
CreateIbarraMaterial(204021, 180058017561.578, 623459.4447, -1223298.225, 1.205336151, 0.050054351, -0.043238626, 0.1, 113.2183524, 7650)
CreateIbarraMaterial(204022, 180058017561.578, 1223298.225, -623459.4447, 1.205336151, 0.043238626, -0.050054351, 0.1, 113.2183524, 7650)
CreateIbarraMaterial(204031, 180058017561.578, 625653.9075, -1223424.644, 1.205336151, 0.056177537, -0.048009832, 0.1, 113.2183524, 7650)
CreateIbarraMaterial(204032, 180058017561.578, 1223424.644, -625653.9075, 1.205336151, 0.048009832, -0.056177537, 0.1, 113.2183524, 7650)

CreateIbarraMaterial(203011, 180058017561.578, 702051.5192, -1354309.914, 1.205336151, 0.045871829, -0.040928267, 0.1, 104.2925995, 7650)
CreateIbarraMaterial(203012, 180058017561.578, 1354309.914, -702051.5192, 1.205336151, 0.040928267, -0.045871829, 0.1, 104.2925995, 7650)
CreateIbarraMaterial(203021, 180058017561.578, 701965.1402, -1339481.674, 1.205336151, 0.045765529, -0.040869411, 0.1, 104.2925995, 7650)
CreateIbarraMaterial(203022, 180058017561.578, 1339481.674, -701965.1402, 1.205336151, 0.040869411, -0.045765529, 0.1, 104.2925995, 7650)
CreateIbarraMaterial(203031, 180058017561.578, 702051.5192, -1354309.914, 1.205336151, 0.045871829, -0.040928267, 0.1, 104.2925995, 7650)
CreateIbarraMaterial(203032, 180058017561.578, 1354309.914, -702051.5192, 1.205336151, 0.040928267, -0.045871829, 0.1, 104.2925995, 7650)

CreateIbarraMaterial(202011, 180058017561.578, 738438.7751, -1454423.758, 1.205336151,0.068331553, -0.058497862 , 0.1, 122.9080048, 7650)
CreateIbarraMaterial(202012, 180058017561.578, 1454423.758, -738438.7751, 1.205336151, 0.058497862, -0.068331553, 0.1, 122.9080048, 7650)
CreateIbarraMaterial(202021, 180058017561.578, 701965.1402, -1339481.674, 1.205336151, 0.045765529, -0.040869411, 0.1, 104.2925995, 7650)
CreateIbarraMaterial(202022, 180058017561.578, 1339481.674, -701965.1402, 1.205336151, 0.040869411, -0.045765529, 0.1, 104.2925995, 7650)
CreateIbarraMaterial(202031, 180058017561.578, 738438.7751, -1454423.758, 1.205336151, 0.068331553, -0.058497862, 0.1, 122.9080048, 7650)
CreateIbarraMaterial(202032, 180058017561.578, 1454423.758, -738438.7751, 1.205336151, 0.058497862, -0.068331553, 0.1, 122.9080048, 7650)

# =============================================================================
# # 3. FOOTING ROTATIONAL STIFFNESS
# =============================================================================

op.uniaxialMaterial('Elastic', 601, 6508426305)
op.uniaxialMaterial('Elastic', 602, 20342903582)
op.uniaxialMaterial('Elastic', 603, 20342903582)
op.uniaxialMaterial('Elastic', 604, 6508426305)


# =============================================================================
# # 4. DEFINE NODES
# =============================================================================

# Define the Footing nodes
op.node(201011, 0, 0)
op.node(201012, 0, 0)
op.node(201013, 0, 0)

op.node(201021, 8200, 0)
op.node(201022, 8200, 0)
op.node(201023, 8200, 0)

op.node(201031, 16400, 0)
op.node(201032, 16400, 0)
op.node(201033, 16400, 0)

op.node(201041, 24600, 0)
op.node(201042, 24600, 0)
op.node(201043, 24600, 0)

# Define Joint nodes
op.node(202011, 0, 3750)
op.node(202012, 275, 4125)
op.node(202013, 0, 4500)
op.node(202014, -275, 4125)

op.node(202021, 8200, 3750)
op.node(202022, 8475, 4125)
op.node(202023, 8200, 4500)
op.node(202024, 7925, 4125)
 
op.node(202031, 16400, 3750)
op.node(202032, 16675, 4125)
op.node(202033, 16400, 4500)
op.node(202034, 16125, 4125)

op.node(202041, 24600, 3750)
op.node(202042, 24875, 4125)
op.node(202043, 24600, 4500)
op.node(202044, 24325, 4125)

op.node(203011, 0, 7650)
op.node(203012, 275, 8025)
op.node(203013, 0, 8400)
op.node(203014, -275, 8025)

op.node(203021, 8200, 7650)
op.node(203022, 8475, 8025)
op.node(203023, 8200, 8400)
op.node(203024, 7925, 8025)

op.node(203031, 16400, 7650)
op.node(203032, 16675, 8025)
op.node(203033, 16400, 8400)
op.node(203034, 16125, 8025)

op.node(203041, 24600, 7650)
op.node(203042, 24875, 8025)
op.node(203043, 24600, 8400)
op.node(203044, 24325, 8025)
 
op.node(204011, 0, 11550)
op.node(204012, 275, 11925)
op.node(204013, 0, 12300)
op.node(204014, -275, 11925)

op.node(204021, 8200, 11550)
op.node(204022, 8475, 11925)
op.node(204023, 8200, 12300)
op.node(204024, 7925, 11925)

op.node(204031, 16400, 11550)
op.node(204032, 16675, 11925)
op.node(204033, 16400, 12300)
op.node(204034, 16125, 11925)


op.node(204041, 24600, 11550)
op.node(204042, 24875, 11925)
op.node(204043, 24600, 12300)
op.node(204044, 24325, 11925)


op.node(205011, 0, 15450)
op.node(205012, 250, 15825)
op.node(205013, 0, 16200)
op.node(205014, -250, 15825)


op.node(205021, 8200, 15450)
op.node(205022, 8450, 15825)
op.node(205023, 8200, 16200)
op.node(205024, 7950, 15825)


op.node(205031, 16400, 15450)
op.node(205032, 16650, 15825)
op.node(205033, 16400, 16200)
op.node(205034, 16150, 15825)


op.node(205041, 24600, 15450)
op.node(205042, 24850, 15825)
op.node(205043, 24600, 16200)
op.node(205044, 24350, 15825)


op.node(206011, 0, 19350)
op.node(206012, 250, 19725)
op.node(206013, 0, 20100)
op.node(206014, -250, 19725)


op.node(206021, 8200, 19350)
op.node(206022, 8450, 19725)
op.node(206023, 8200, 20100)
op.node(206024, 7950, 19725)

op.node(206031, 16400, 19350)
op.node(206032, 16650, 19725)
op.node(206033, 16400, 20100)
op.node(206034, 16150, 19725)

op.node(206041, 24600, 19350)
op.node(206042, 24850, 19725)
op.node(206043, 24600, 20100)
op.node(206044, 24350, 19725)

# Define the leaning column nodes
op.node(306, 32800, 20100)
op.node(305, 32800, 16200)
op.node(304, 32800, 12300)
op.node(303, 32800, 8400)
op.node(302, 32800, 4500)
op.node(301, 32800, 0)

# 5. DEFINE THE NODE FIXITIES

op.fix(201011, 1, 1, 1)
op.fix(201021, 1, 1, 1)
op.fix(201031, 1, 1, 1)
op.fix(201041, 1, 1, 1)

# Define the leaning column node fixity
op.fix(301, 1, 1, 1)

# =============================================================================
# # 6. DEFINE ELEMENTS
# =============================================================================
colTransf = 1
beamTransf = 2
leanTransf = 3

op.geomTransf('PDelta', colTransf)
op.geomTransf('Linear', beamTransf)
op.geomTransf('PDelta', leanTransf)

# primaryGeomTransT = 1
# gravFrameGeomTranf = 2

# op.geomTransf('PDelta', primaryGeomTransT)


# # # 6a. Elastic Column elements # # #  #
 
#op.element('elasticBeamColumn', eleTag, iNode, jNode, A, E, Iz, transfTag)

op.element('elasticBeamColumn', 30501, 205013, 206011, 175000, 29.16657333, 1276041667,colTransf )
op.element('elasticBeamColumn', 30502, 205023, 206021, 250000, 29.16657333, 1822916667, colTransf)
op.element('elasticBeamColumn', 30503, 205033, 206031, 250000, 29.16657333, 1822916667, colTransf)
op.element('elasticBeamColumn', 30504, 205043, 206041, 175000, 29.16657333, 1276041667, colTransf)

op.element('elasticBeamColumn', 30401, 204013, 205011, 175000, 29.16657333, 1407832248, colTransf)
op.element('elasticBeamColumn', 30402, 204023, 205021, 250000, 29.16657333, 2258371209, colTransf)
op.element('elasticBeamColumn', 30403, 204033, 205031, 250000, 29.16657333, 2258371209, colTransf)
op.element('elasticBeamColumn', 30404, 204043, 205041, 175000, 29.16657333, 1407832248, colTransf)

op.element('elasticBeamColumn', 30301, 203013, 204011, 220000, 29.16657333, 2132251648, colTransf)
op.element('elasticBeamColumn', 30302, 203023, 204021, 302500, 29.16657333, 3423486968, colTransf)
op.element('elasticBeamColumn', 30303, 203033, 204031, 302500, 29.16657333, 3423486968, colTransf)
op.element('elasticBeamColumn', 30304, 203043, 204041, 220000, 29.16657333, 2132251648, colTransf)

op.element('elasticBeamColumn', 30201, 202013, 203011, 220000, 29.16657333, 2405049714, colTransf)
op.element('elasticBeamColumn', 30202, 202023, 203021, 302500, 29.16657333, 3962149459, colTransf)
op.element('elasticBeamColumn', 30203, 202033, 203031, 302500, 29.16657333, 3962149459, colTransf)
op.element('elasticBeamColumn', 30204, 202043, 203041, 220000, 29.16657333, 2405049714, colTransf)

op.element('elasticBeamColumn', 30101, 201013, 202011, 220000, 29.16657333, 2952210888, colTransf)
op.element('elasticBeamColumn', 30102, 201023, 202021, 302500, 29.16657333, 4878061226, colTransf)
op.element('elasticBeamColumn', 30103, 201033, 202031, 302500, 29.16657333, 4878061226, colTransf)
op.element('elasticBeamColumn', 30104, 201043, 202041, 220000, 29.16657333, 2952210888, colTransf)

# =============================================================================
# 6b. Elastic Beam elements 
# =============================================================================
op.element('elasticBeamColumn', 20601, 206012, 206024, 300000, 29.16657333, 6215625000, beamTransf)
op.element('elasticBeamColumn', 20602, 206022, 206034, 300000, 29.16657333, 6215625000, beamTransf)
op.element('elasticBeamColumn', 20603, 206032, 206044, 300000, 29.16657333, 6215625000, beamTransf)

op.element('elasticBeamColumn', 20501, 205012, 205024, 300000, 29.16657333, 6215625000, beamTransf)
op.element('elasticBeamColumn', 20502, 205022, 205034, 300000, 29.16657333, 6215625000, beamTransf)
op.element('elasticBeamColumn', 20503, 205032, 205044, 300000, 29.16657333, 6215625000, beamTransf)

op.element('elasticBeamColumn', 20401, 204012, 204024, 300000, 29.16657333, 6173437500, beamTransf)
op.element('elasticBeamColumn', 20402, 204022, 204034, 300000, 29.16657333, 6173437500, beamTransf)
op.element('elasticBeamColumn', 20403, 204032, 204044, 300000, 29.16657333, 6173437500, beamTransf)

op.element('elasticBeamColumn', 20301, 203012, 203024, 300000, 29.16657333, 6173437500, beamTransf)
op.element('elasticBeamColumn', 20302, 203022, 203034, 300000, 29.16657333, 6173437500, beamTransf)
op.element('elasticBeamColumn', 20303, 203032, 203044, 300000, 29.16657333, 6173437500, beamTransf)

op.element('elasticBeamColumn', 20201, 202012, 202024, 300000, 29.16657333, 6173437500, beamTransf)
op.element('elasticBeamColumn', 20202, 202022, 202034, 300000, 29.16657333, 6173437500, beamTransf)
op.element('elasticBeamColumn', 20203, 202032, 202044, 300000, 29.16657333, 6173437500, beamTransf)

# =============================================================================
# # 6c. Define the column base rotational spring
# =============================================================================

rotSpring2D(6011, 201011, 201012, 601)
rotSpring2D(6012, 201012, 201013, 301011)

rotSpring2D(6021, 201021, 201022, 602)
rotSpring2D(6022, 201022, 201023, 301021)

rotSpring2D(6031, 201031, 201032, 603)
rotSpring2D(6032, 201032, 201033, 301031)

rotSpring2D(6041, 201041, 201042, 604)
rotSpring2D(6042, 201042, 201043, 301041)

# =============================================================================
# # 6d. Define the Joint elements
# =============================================================================
#op.element('Joint2D', eleTag, Nd1, Nd2, Nd3, Nd4, NdC, Mat1, Mat2, Mat3, Mat4, MatC, LrgDspTag)

lrgDsp = 0

# Level 206
op.element('Joint2D', 40601, 206011, 206012, 206013, 206014, 206015, 305011, 206011, 49999, 49999, 40601, lrgDsp)
op.element('Joint2D', 40602, 206021, 206022, 206023, 206024, 206025, 305021, 206021, 49999, 206012, 40602, lrgDsp)
op.element('Joint2D', 40603, 206031, 206032, 206033, 206034, 206035, 305031, 206031, 49999, 206022, 40603, lrgDsp)
op.element('Joint2D', 40604, 206041, 206042, 206043, 206044, 206045, 305041, 49999, 49999, 206032, 40604, lrgDsp)

op.element('Joint2D', 40501, 205011, 205012, 205013, 205014, 205015, 304011, 205011, 305011, 49999, 40501, lrgDsp)
op.element('Joint2D', 40502, 205021, 205022, 205023, 205024, 205025, 304021, 205021, 305021, 205012, 40502, lrgDsp)
op.element('Joint2D', 40503, 205031, 205032, 205033, 205034, 205035, 304031, 205031, 305031, 205022, 40503, lrgDsp)
op.element('Joint2D', 40504, 205041, 205042, 205043, 205044, 205045, 304041,  49999, 305041, 205032, 40504, lrgDsp)

op.element('Joint2D', 40401, 204011, 204012, 204013, 204014, 204015, 303011, 204011, 304011, 49999, 40401, lrgDsp)
op.element('Joint2D', 40402, 204021, 204022, 204023, 204024, 204025, 303021, 204021, 304021, 204012, 40402, lrgDsp)
op.element('Joint2D', 40403, 204031, 204032, 204033, 204034, 204035, 303031, 204031, 304031, 204022, 40403, lrgDsp)
op.element('Joint2D', 40404, 204041, 204042, 204043, 204044, 204045, 303041, 49999, 304041, 204032, 40404, lrgDsp)

op.element('Joint2D', 40301, 203011, 203012, 203013, 203014, 203015, 302011, 203011, 303011, 49999, 40301, lrgDsp)
op.element('Joint2D', 40302, 203021, 203022, 203023, 203024, 203025, 302021, 203021, 303021, 203012, 40302, lrgDsp)
op.element('Joint2D', 40303, 203031, 203032, 203033, 203034, 203035, 302031, 203031, 303031, 203022, 40303, lrgDsp)
op.element('Joint2D', 40304, 203041, 203042, 203043, 203044, 203045, 302041, 49999, 303041, 203032, 40304, lrgDsp)

op.element('Joint2D', 40201, 202011, 202012, 202013, 202014, 202015, 301011, 202011, 302011, 49999, 40201, lrgDsp)
op.element('Joint2D', 40202, 202021, 202022, 202023, 202024, 202025, 301021, 202021, 302021, 202012, 40202, lrgDsp)
op.element('Joint2D', 40203, 202031, 202032, 202033, 202034, 202035, 301031, 202031, 302031, 202022, 40203, lrgDsp)
op.element('Joint2D', 40204, 202041, 202042, 202043, 202044, 202045, 301041, 49999, 302041, 202032, 40204, lrgDsp)

# 6e. Define the leaning frame elements
A_strut = 1e7
E_strut =  1.00 * 29000.0 * 6.895* 1.0e-3 # KN/mm^2)
IOfZero = 1.0e-3
I_strut = 1e7
strutMatT = 599

# Define the material for the Truss elements
op.uniaxialMaterial('Elastic', strutMatT, E_strut)

op.element('elasticBeamColumn', 5051, 305, 306, A_strut, E_strut, IOfZero, leanTransf)
op.element('elasticBeamColumn', 5041, 304, 305, A_strut, E_strut, IOfZero, leanTransf)
op.element('elasticBeamColumn', 5031, 303, 304, A_strut, E_strut, IOfZero, leanTransf)
op.element('elasticBeamColumn', 5021, 302, 303, A_strut, E_strut, IOfZero, leanTransf)
op.element('elasticBeamColumn', 5011, 301, 302, A_strut, E_strut, IOfZero, leanTransf)

# Consider changing nodes for connecting leaning columns as per your original note
op.element('Truss', 5062, 206043, 306, A_strut, strutMatT)
op.element('Truss', 5052, 205043, 305, A_strut, strutMatT)
op.element('Truss', 5042, 204043, 304, A_strut, strutMatT)
op.element('Truss', 5032, 203043, 303, A_strut, strutMatT)
op.element('Truss', 5022, 202043, 302, A_strut, strutMatT)

# =============================================================================
# # 7. GRAVITY LOADS
# =============================================================================

op.timeSeries('Linear', 1)
op.pattern('Plain', 1, 1)

# UDL on beams
op.eleLoad('-ele', 20601, '-type', '-beamUniform', -0.10615539)
op.eleLoad('-ele', 20602, '-type', '-beamUniform', -0.10615539)
op.eleLoad('-ele', 20603, '-type', '-beamUniform', -0.10615539)

op.eleLoad('-ele', 20501, '-type', '-beamUniform', -0.10615539)
op.eleLoad('-ele', 20502, '-type', '-beamUniform', -0.10615539)
op.eleLoad('-ele', 20503, '-type', '-beamUniform', -0.10615539)

op.eleLoad('-ele', 20401, '-type', '-beamUniform', -0.106849216)
op.eleLoad('-ele', 20402, '-type', '-beamUniform', -0.106849216)
op.eleLoad('-ele', 20403, '-type', '-beamUniform', -0.106849216)

op.eleLoad('-ele', 20301, '-type', '-beamUniform', -0.106849216)
op.eleLoad('-ele', 20302, '-type', '-beamUniform', -0.106849216)
op.eleLoad('-ele', 20303, '-type', '-beamUniform', -0.106849216)

op.eleLoad('-ele', 20201, '-type', '-beamUniform', -0.106849216)
op.eleLoad('-ele', 20202, '-type', '-beamUniform', -0.106849216)
op.eleLoad('-ele', 20203, '-type', '-beamUniform', -0.106849216)

op.timeSeries('Linear', 2)
op.pattern('Plain', 2, 2)
              
# Leaning column loads
op.load(306, 0, -66.9375, 0)
op.load(305, 0, -66.9375, 0)
op.load(304, 0, -82.29375, 0)
op.load(303, 0, -82.29375, 0)
op.load(302, 0, -97.96875, 0)

print("loads are defined to nodes:")
# Check for isolated nodes (nodes with no elements)
all_nodes = set(op.getNodeTags())
nodes_in_elements = set()
for ele in op.getEleTags():
    nodes_in_elements.update(op.eleNodes(ele))
isolated = all_nodes - nodes_in_elements
if isolated:
    print(f"WARNING: Isolated nodes found: {isolated}")
else:
    print("All nodes are connected to at least one element.")

# =============================================================================
# defining masses to modes
# =============================================================================

smallMass1 = 1e-4
smallMass2 = 1e-4
smallMass3 = 1

# SMALL MASSES

for node in [ 201011,201012,201013,201021,201022,201023,201031,201032,201033,201041,201042,201043]:
    op.mass(node, smallMass1, smallMass2, smallMass3)
    
# BUILDING MASSES

# assign mass in X and y direction
def assign_mass(nodes, m):
    for n in nodes:
        op.mass(n, m, m, smallMass3)

# Level 206
assign_mass([206011,206012,206013,206014], 0.010766552)
assign_mass([206021,206022,206023,206024], 0.021332416)
assign_mass([206031,206032,206033,206034], 0.021332416)
assign_mass([206041,206042,206043,206044], 0.010766552)

# Level 205
assign_mass([205011,205012,205013,205014], 0.010766552)
assign_mass([205021,205022,205023,205024], 0.021332416)
assign_mass([205031,205032,205033,205034], 0.021332416)
assign_mass([205041,205042,205043,205044], 0.010766552)

# Level 204
assign_mass([204011,204012,204013,204014], 0.010856862)
assign_mass([204021,204022,204023,204024], 0.021437777)
assign_mass([204031,204032,204033,204034], 0.021437777)
assign_mass([204041,204042,204043,204044], 0.010856862)

# Level 203
assign_mass([203011,203012,203013,203014], 0.010856862)
assign_mass([203021,203022,203023,203024], 0.021437777)
assign_mass([203031,203032,203033,203034], 0.021437777)
assign_mass([203041,203042,203043,203044], 0.010856862)

# Level 202
assign_mass([202011,202012,202013,202014], 0.010940959)
assign_mass([202021,202022,202023,202024], 0.021553412)
assign_mass([202031,202032,202033,202034], 0.021553412)
assign_mass([202041,202042,202043,202044], 0.010940959)

# assign small mass to central node of the joint2D
# for n in [206015,206025,206035,206045,
#           205015,205025,205035,205045,
#           204015,204025,204035,204045,
#           203015,203025,203035,203045,
#           202015,202025,202035,202045,
#           201015,201025,201035,201045]:
#     op.mass(n,smallMass1,smallMass1,smallMass1 ,0)

# 🔍 SANITY CHECK : Support check
# base_nodes = [201011, 201021, 201031, 201041]

# for n in base_nodes:
#     try:
#         print("Node", n, "coords:", op.nodeCoord(n))
#     except:
#         print("Node", n, "NOT FOUND ")
        
print(op.nodeCoord(206015))  # should exist

# rayleigh damping 

periodForRayleighDamping_1 = 1.84
periodForRayleighDamping_2 = 0.34
dampRatF =	1.0
dampRat	= 0.050
omegaI = (2.0 * math.pi) / periodForRayleighDamping_1
omegaJ = (2.0 * math.pi) / periodForRayleighDamping_2

alpha1Coeff = (2.0 * omegaI * omegaJ) / (omegaI + omegaJ)
alpha2Coeff = (2.0) / (omegaI + omegaJ)

alpha1 = alpha1Coeff * dampRat * dampRatF
alpha2 = alpha2Coeff * dampRat * dampRatF

alpha2ToUse = 1.1 * alpha2

op.region(1, '-eleRange', 20201, 30504, '-rayleigh', alpha1, 0, alpha2ToUse, 0)

op.eigen(10)
floor_nodes = [202013, 203013, 204013, 205013, 206013]

# =============================================================================
# ############ model complete ############
# =============================================================================
# gravity analysis 

# Integrator (LoadControl)
op.integrator('LoadControl', 0.10, 1, 0.10, 0.10)

# Convergence test
# testType, tolerance, maxIter, printFlag
op.test('NormDispIncr', 1.0e-6, 10, 0)

# Solution algorithm
op.algorithm('Newton')
op.numberer('RCM')
op.constraints('Transformation')
op.system('SparseGeneral', '-piv')
# setting recorder for base reactions
# Record the global forces of the bottom-most elastic columns

# op.recorder('Element', '-file', str(GRAVITY_RECORDER_DIR / 'base_column_forces.out'), '-time', '-ele', 30101, 30102, 30103, 30104, 'globalForce')

op.recorder(
    'Element', '-file', str(GRAVITY_RECORDER_DIR / 'base_spring_local_forces.out'),
    '-time', '-ele', 6011, 6012, 'localForce'
)
op.recorder(
    'Node', '-file', str(GRAVITY_RECORDER_DIR / 'support_reactions.out'),
    '-time', '-node', 201013, 201023, 201033, 201043, 301,
    '-dof', 1, 2,    'reaction'
)
op.recorder(
    'Node', '-file', str(GRAVITY_RECORDER_DIR / 'roof_displacement.out'),
    '-closeOnWrite', '-node', 206043, '-dof', 1, 'disp'
)

op.analysis('Static')

# Perform gravity analysis (5 steps)
ok = op.analyze(10)

# Error handling
if ok != 0:
    print("*** Gravity Load application failed!!!")
    raise Exception("ERROR - stop analysis")

# Do not allow gravity recorder files to receive cyclic-pushover increments.
op.remove('recorders')

# Use the primary-frame roof node consistently for the gravity reference and
# the subsequent cyclic displacement-control analysis.
ctrlNode = 206043
ctrlDOF = 1
roofHeight = 20100.0

u_grav = op.nodeDisp(ctrlNode, ctrlDOF)
print(f"displacement after gravity analysis in x direction : {u_grav: .4f}")

op.reactions()

# Read the axial force (local Y) from the bottom elements of the first story
# eleResponse(eleTag, 'force') returns an array. Index 1 is the axial force at node i.
R_1 = op.nodeReaction(201013,2)
print("reaction at node 201013 :  ", R_1)

R1 = op.eleResponse(30101, 'force')[1] 
R2 = op.eleResponse(30102, 'force')[1]
R3 = op.eleResponse(30103, 'force')[1]
R4 = op.eleResponse(30104, 'force')[1]

print(f"reaction at col 1 in y direction: {R1:.2f}")
print(f"reaction at col 2 in y direction: {R2:.2f}")
print(f"reaction at col 3 in y direction: {R3:.2f}")
print(f"reaction at col 4 in y direction: {R4:.2f}")

numEigen = 3
λ_values = op.eigen(numEigen)             # λ1, λ2
ω_values = [λ**0.5 for λ in λ_values]     #  (rad/sec)
f_values = [ω/(2*3.14) for ω in ω_values]  # hz
T_values = [1/f for f in f_values]

# nodes_list=[201011,202013, 203013, 204013, 205013, 206013]
# mode_shapes = {}  # mode_shapes[mode][node] = (Ux, Uy, Rz)
# for m in range(1,4):   
#     mode_shapes[m] = {}
#     print('modeshape:',m)
#     for n in nodes_list:
#         vec = op.nodeEigenvector(n, m)   
#         mode_shapes[m][n] = tuple(vec)
#         print('vec: ',vec)o
        
print("Natural periods (s):", [f"{T:.3f}" for T in T_values])
print("Angular frequencies (rad/s):", [f"{ω:.3f}" for ω in ω_values])
print("Natural frequencies (Hz):", [f"{f:.3f}" for f in f_values])

op.loadConst('-time', 0.0)
op.wipeAnalysis()


# =============================================================================
# CYCLIC PUSHOVER ANALYSIS
# Story F-D response and backbone from completed load reversal points
# =============================================================================

# Node 306 belongs to the leaning column.  Control the loaded primary-frame
# roof node instead, which is also the roof node used by the story responses.
ctrlNode = 206043
ctrlDOF = 1
roofHeight = 20100.0

u_grav_cyclic = op.nodeDisp(ctrlNode, ctrlDOF)
print(f"Control node displacement after gravity = {u_grav_cyclic:.4f} mm")
ctrlNode=306 
# Lateral load is applied to primary frame nodes
floor_nodes = [202043, 203043, 204043, 205043, 206043]

floor_heights = {
    202043: 4500.0,
    203043: 8400.0,
    204043: 12300.0,
    205043: 16200.0,
    206043: 20100.0,
}

latPatternTag = 100
latSeriesTag = 100

op.timeSeries("Linear", latSeriesTag)
op.pattern("Plain", latPatternTag, latSeriesTag)

sum_h = sum(floor_heights[n] for n in floor_nodes)

for n in floor_nodes:
    op.load(n, floor_heights[n] / sum_h, 0.0, 0.0)

# =============================================================================
# STORY DEFINITIONS
# =============================================================================

primary_story_columns = {
    1: [30101, 30102, 30103, 30104],
    2: [30201, 30202, 30203, 30204],
    3: [30301, 30302, 30303, 30304],
    4: [30401, 30402, 30403, 30404],
    5: [30501, 30502, 30503, 30504],
}

# These leaning-column members carry gravity load and use the PDelta
# transformation. Include their global horizontal force in each story total.
leaning_story_columns = {
    1: [5011],
    2: [5021],
    3: [5031],
    4: [5041],
    5: [5051],
}

story_columns = {
    story: primary_story_columns[story] + leaning_story_columns[story]
    for story in primary_story_columns
}
    
# Use primary frame nodes for interstory displacement
story_top_nodes = {
    1: 202043,
    2: 203043,
    3: 204043,
    4: 205043,
    5: 206043,
}

story_bottom_nodes = {
    1: 201043,
    2: 202043,
    3: 203043,
    4: 204043,
    5: 205043,
}

story_heights = {
    1: 4500.0,
    2: 3900.0,
    3: 3900.0,
    4: 3900.0,
    5: 3900.0,
}

story_top_u_grav = {
    story: op.nodeDisp(node, 1)
    for story, node in story_top_nodes.items()
}

story_bottom_u_grav = {
    story: op.nodeDisp(node, 1)
    for story, node in story_bottom_nodes.items()
}

# =============================================================================
# STORAGE
# =============================================================================

results = [{
    "roof_disp_mm": u_grav_cyclic,
    "roof_drift": 0.0,
    "base_shear": 0.0,
    "is_reversal": False,
}]

story_results = []
base_reversal_results = []
story_reversal_results = []

# =============================================================================
# CONVERGENCE SETTINGS
# =============================================================================

TEST_TYPES = ["NormDispIncr"]

ALGORITHMS = [
    ("KrylovNewton",),
    ("NewtonLineSearch", "-type", "Bisection"),
]

TRY_LEVELS = [
    ("L0", 1.0, 1.0e-4, 150),
    ("L1", 5.0, 1.0e-4, 300),
    ("L2", 10.0, 1.0e-3, 500),
    ("L3", 20.0, 1.0e-3, 800),
]

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

def get_horizontal_restoring_force(element_tags):
    """Return positive global restoring force for positive displacement."""
    lower_end_horizontal_force = 0.0

    for ele in element_tags:
        # 2D globalForce = [Fx_i, Fy_i, M_i, Fx_j, Fy_j, M_j]
        forces = op.eleResponse(ele, "globalForce")
        if forces is None or len(forces) < 6:
            raise RuntimeError(
                f"Could not obtain 2D global end forces for element {ele}."
            )
        lower_end_horizontal_force += forces[0]

    # The lower-end internal force opposes positive lateral displacement.
    return -lower_end_horizontal_force


def get_story_force_components(story):
    primary_force = get_horizontal_restoring_force(
        primary_story_columns[story]
    )
    pdelta_force = get_horizontal_restoring_force(
        leaning_story_columns[story]
    )
    total_force = primary_force + pdelta_force
    return primary_force, pdelta_force, total_force


def setup_static_analysis(dU, test_type, tol, n_iter, algo):
    op.wipeAnalysis()
    op.constraints("Transformation")
    op.numberer("RCM")
    op.system("SparseGeneral", "-piv")
    op.test(test_type, tol, n_iter, 0)
    op.algorithm(*algo)
    op.integrator("DisplacementControl", ctrlNode, ctrlDOF, dU)
    op.analysis("Static")


def record_step():
    u_roof = op.nodeDisp(ctrlNode, ctrlDOF)
    v_base = op.getLoadFactor(latPatternTag)

    if not np.isfinite(u_roof) or not np.isfinite(v_base):
        return -1

    if abs(v_base) > 1.0e5:
        return -1

    roof_drift = (u_roof - u_grav_cyclic) / roofHeight

    results.append({
        "roof_disp_mm": u_roof,
        "roof_drift": roof_drift,
        "base_shear": v_base,
        "is_reversal": False,
    })

    for story in sorted(story_columns):
        top_node = story_top_nodes[story]
        bottom_node = story_bottom_nodes[story]

        u_top = op.nodeDisp(top_node, 1)
        u_bottom = op.nodeDisp(bottom_node, 1)

        interstory_disp = (
            (u_top - u_bottom)
            - (story_top_u_grav[story] - story_bottom_u_grav[story])
        )

        story_drift = interstory_disp / story_heights[story]
        primary_force, pdelta_force, story_force = (
            get_story_force_components(story)
        )

        if not np.isfinite(interstory_disp) or not np.isfinite(story_force):
            return -1

        story_results.append({
            "target_id": active_target_id,
            "target_roof_drift": active_target_roof_drift,
            "story": story,
            "roof_disp_mm": u_roof,
            "roof_drift": roof_drift,
            "top_node": top_node,
            "bottom_node": bottom_node,
            "interstory_disp_rel_gravity_mm": interstory_disp,
            "story_drift": story_drift,
            "primary_frame_restoring_force": primary_force,
            "pdelta_restoring_force": pdelta_force,
            "story_restoring_force": story_force,
            "is_reversal": False,
        })

    return 0

def record_load_reversal(target_id, target_roof_drift):
    u_roof = op.nodeDisp(ctrlNode, ctrlDOF)
    roof_drift = (u_roof - u_grav_cyclic) / roofHeight
    base_shear = op.getLoadFactor(latPatternTag)

    base_reversal_results.append({
        "target_id": target_id,
        "target_roof_drift": target_roof_drift,
        "roof_disp_mm": u_roof,
        "roof_drift": roof_drift,
        "base_shear": base_shear,
    })

    # Keep the exact completed target in compact recorder exports.  The data
    # used for plots and the backbone itself remain otherwise unchanged.
    if results:
        results[-1]["is_reversal"] = True

    for story in sorted(story_columns):
        top_node = story_top_nodes[story]
        bottom_node = story_bottom_nodes[story]

        u_top = op.nodeDisp(top_node, 1)
        u_bottom = op.nodeDisp(bottom_node, 1)

        interstory_disp = (
            (u_top - u_bottom)
            - (story_top_u_grav[story] - story_bottom_u_grav[story])
        )

        story_drift = interstory_disp / story_heights[story]
        primary_force, pdelta_force, story_force = (
            get_story_force_components(story)
        )

        story_reversal_results.append({
            "target_id": target_id,
            "target_roof_drift": target_roof_drift,
            "story": story,
            "interstory_disp_rel_gravity_mm": interstory_disp,
            "story_drift": story_drift,
            "primary_frame_restoring_force": primary_force,
            "pdelta_restoring_force": pdelta_force,
            "story_restoring_force": story_force,
        })

        for history_row in reversed(story_results):
            if history_row["story"] == story:
                history_row["is_reversal"] = True
                break

def try_one_increment(dU):
    last_ok = 0

    for level_name, divisor, tol, n_iter in TRY_LEVELS:
        dU_try = dU / divisor

        for test_type in TEST_TYPES:
            for algo in ALGORITHMS:
                setup_static_analysis(dU_try, test_type, tol, n_iter, algo)
                last_ok = op.analyze(1)

                if last_ok == 0:
                    if level_name != "L0":
                        print(
                            f"    {level_name}: dU/{divisor:.0f}, "
                            f"tol={tol:.0e}, test={test_type}, algo={algo[0]}"
                        )
                    return 0

    return last_ok

## main function to run the analysis to a target displacement
def run_to_target(target_disp, dU_abs=0.02):
    start_disp = op.nodeDisp(ctrlNode, ctrlDOF)
    estimated_steps = int(np.ceil(abs(target_disp - start_disp) / dU_abs))
    max_steps = max(estimated_steps + 5000, 30000)

    for step_count in range(max_steps):
        current = op.nodeDisp(ctrlNode, ctrlDOF)
        remaining = target_disp - current

        if abs(remaining) < 1.0e-6:
            return 0

        direction = 1.0 if remaining > 0.0 else -1.0
        dU = direction * min(dU_abs, abs(remaining))

        ok = try_one_increment(dU)

        if ok != 0:
            current_u = op.nodeDisp(ctrlNode, ctrlDOF)
            current_drift = (current_u - u_grav_cyclic) / roofHeight
            target_drift = (target_disp - u_grav_cyclic) / roofHeight

            print(
                f"Failed at U = {current_u:.4f} mm, "
                f"current drift = {current_drift * 100:.3f}%, "
                f"target drift = {target_drift * 100:.3f}%"
            )
            return ok

        rec_ok = record_step()

        if rec_ok != 0:
            print("Stopped because response became non-finite or unrealistic.")
            return -1

        if step_count % 200 == 0:
            print(
                f"    step {step_count}, "
                f"U = {op.nodeDisp(ctrlNode, ctrlDOF):.3f} mm, "
                f"target = {target_disp:.3f} mm"
            )

    print("Failed: maximum number of pushover increments exceeded.")
    return -1

# =============================================================================
# DRIFT PROTOCOL: 3 CYCLES AT EACH DRIFT LEVEL
# =============================================================================

peak_drifts = [
    0.0005,
    0.0010,
    0.0050,
    0.0100,
    0.0150,
    0.0200,
    0.0250,
    0.0300,
    0.0350,
    0.0400,
    0.045
]

drift_protocol = []

for peak in peak_drifts:
    for cycle in range(CYCLES_PER_LEVEL):
        drift_protocol.append(peak)
        drift_protocol.append(-peak)

# =============================================================================
# RUN CYCLIC PUSHOVER
# =============================================================================

ok = 0
completed_target_drifts = []
active_target_id = -1
active_target_roof_drift = np.nan

for target_id, drift in enumerate(drift_protocol):
    active_target_id = target_id
    active_target_roof_drift = drift
    target = u_grav_cyclic + drift * roofHeight
    print(f"Target drift = {drift:.5f}, target disp = {target:.3f} mm")

    results_checkpoint = len(results)
    story_results_checkpoint = len(story_results)

    if abs(drift) <= 0.01:
        step = 0.25
    elif abs(drift) <= 0.02:
        step = 0.5
    else:
        step = 0.5

    ok = run_to_target(target, dU_abs=step)

    if ok == 0:
        completed_target_drifts.append(drift)
        record_load_reversal(target_id, drift)
    else:
        # Remove incomplete failed branch from final plots
        if os.environ.get("ID2433_EXPORT_COMPARISON") != "1":
            del results[results_checkpoint:]
            del story_results[story_results_checkpoint:]

        print(
            f"Analysis stopped before completing target drift {drift * 100:.3f}%."
        )

        if len(completed_target_drifts) > 0:
            print(
                f"Last completed target drift = "
                f"{completed_target_drifts[-1] * 100:.3f}%"
            )

        break

if os.environ.get("ID2433_EXPORT_COMPARISON") == "1":
    # Export accepted samples directly, without recorder rounding or filtering.
    pd.DataFrame(results).to_csv(OUTPUT_DIR / "intermediate_roof.csv", index=False)
    pd.DataFrame(story_results).to_csv(OUTPUT_DIR / "intermediate_stories.csv", index=False)
    pd.DataFrame(base_reversal_results).to_csv(OUTPUT_DIR / "intermediate_peaks.csv", index=False)
    summary = {
        "status": "complete" if ok == 0 else "incomplete",
        "cycles_per_level": CYCLES_PER_LEVEL,
        "peak_drifts": peak_drifts,
        "requested_targets": drift_protocol,
        "completed_targets": completed_target_drifts,
        "roof_height_mm": roofHeight,
        "gravity_roof_displacement_mm": u_grav_cyclic,
        "floor_load_weights": [floor_heights[n] / sum_h for n in floor_nodes],
        "incomplete_branch_removed_by_source_runner": False,
    }
    (OUTPUT_DIR / "intermediate_summary.json").write_text(json.dumps(summary, indent=2))
    op.wipe()
    sys.exit(0 if ok == 0 else 2)

# =============================================================================
# BASE SHEAR - ROOF DRIFT PLOT
# =============================================================================

def format_recorder_number(value):
    """Use readable fixed decimals in CSVs without rounding analysis data."""
    if pd.isna(value):
        return ""

    if isinstance(value, (int, np.integer)) and not isinstance(value, bool):
        return str(int(value))

    if isinstance(value, (float, np.floating)):
        value = float(value)
        decimal_places = 3 if abs(value) >= 1.0 else 4
        if abs(value) < 0.5 * 10.0 ** (-decimal_places):
            value = 0.0
        return f"{value:.{decimal_places}f}"

    return value


def write_recorder_csv(dataframe, path, columns=None):
    """Write formatted display values; leave in-memory data untouched."""
    recorder_dataframe = dataframe.copy()
    if columns is not None:
        recorder_dataframe = recorder_dataframe.loc[:, columns]

    for column in recorder_dataframe.columns:
        if pd.api.types.is_float_dtype(recorder_dataframe[column]):
            recorder_dataframe[column] = recorder_dataframe[column].map(
                format_recorder_number
            )

    recorder_dataframe.to_csv(path, index=False)


def interpolate_record_row(start, end, displacement_column, displacement):
    """Create a CSV-only point on a fixed displacement grid."""
    displacement_range = end[displacement_column] - start[displacement_column]
    fraction = (
        (displacement - start[displacement_column]) / displacement_range
    )
    interpolated = dict(start)

    for column in (
        "roof_disp_mm",
        "roof_drift",
        "interstory_disp_rel_gravity_mm",
        "story_drift",
        "primary_frame_restoring_force",
        "pdelta_restoring_force",
        "story_restoring_force",
        "base_shear",
    ):
        if column in start and column in end:
            interpolated[column] = start[column] + fraction * (
                end[column] - start[column]
            )

    interpolated[displacement_column] = displacement
    interpolated["is_reversal"] = False
    return interpolated


def compact_history(dataframe, displacement_column, grid_origin):
    """Keep 10-mm grid crossings plus exact completed reversal points."""
    if dataframe.empty:
        return dataframe.copy()

    full_rows = dataframe.to_dict("records")
    compact_rows = []

    def append_row(row):
        row = dict(row)
        if (
            compact_rows
            and abs(
                row[displacement_column]
                - compact_rows[-1][displacement_column]
            ) < 1.0e-8
        ):
            if row.get("is_reversal", False):
                compact_rows[-1] = row
            return
        compact_rows.append(row)

    append_row(full_rows[0])

    for start, end in zip(full_rows, full_rows[1:]):
        start_displacement = start[displacement_column]
        end_displacement = end[displacement_column]
        delta_displacement = end_displacement - start_displacement

        if abs(delta_displacement) > 1.0e-12:
            lower, upper = sorted((start_displacement, end_displacement))
            first_index = math.ceil(
                (lower - grid_origin - 1.0e-10) / RECORDER_INTERVAL_MM
            )
            last_index = math.floor(
                (upper - grid_origin + 1.0e-10) / RECORDER_INTERVAL_MM
            )
            grid_points = [
                grid_origin + index * RECORDER_INTERVAL_MM
                for index in range(first_index, last_index + 1)
            ]

            if delta_displacement < 0.0:
                grid_points.reverse()

            for grid_point in grid_points:
                if lower - 1.0e-10 <= grid_point <= upper + 1.0e-10:
                    append_row(
                        interpolate_record_row(
                            start, end, displacement_column, grid_point
                        )
                    )

        if end.get("is_reversal", False):
            append_row(end)

    compact_dataframe = pd.DataFrame(compact_rows)
    compact_dataframe["record_type"] = np.where(
        compact_dataframe["is_reversal"],
        "load_reversal",
        "10_mm_interval",
    )
    if not compact_dataframe.iloc[0]["is_reversal"]:
        compact_dataframe.loc[compact_dataframe.index[0], "record_type"] = "initial"

    return compact_dataframe


if len(results) > 1:
    full_cyclic_results = pd.DataFrame(results)
    full_cyclic_results = full_cyclic_results.replace([np.inf, -np.inf], np.nan).dropna()

    full_cyclic_results = full_cyclic_results[
        abs(full_cyclic_results["base_shear"]) < 1.0e5
    ]
    full_cyclic_results = full_cyclic_results[
        abs(full_cyclic_results["roof_drift"]) <= 0.06
    ]

    cyclic_results = compact_history(
        full_cyclic_results,
        displacement_column="roof_disp_mm",
        grid_origin=ROOF_RECORD_GRID_ORIGIN_MM,
    )

    write_recorder_csv(
        cyclic_results,
        CYCLIC_RESULTS_DIR / "cyclic_pushover_results.csv",
        columns=["roof_disp_mm", "roof_drift", "base_shear", "record_type"],
    )

    plt.figure(figsize=(7, 5))
    plt.plot(
        full_cyclic_results["roof_drift"] * 100.0,
        full_cyclic_results["base_shear"],
        "-",
        linewidth=1.2
    )

    plt.axhline(0.0, color="black", linewidth=0.8)
    plt.axvline(0.0, color="black", linewidth=0.8)

    plt.xlabel("Roof drift (%)")
    plt.ylabel("Base shear")
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(CYCLIC_RESULTS_DIR / "cyclic_pushover_curve.png", dpi=300)
    plt.show()

else:
    print("No cyclic pushover points were recorded.")

# =============================================================================
# STORY FORCE - INTERSTORY DISPLACEMENT PLOTS
# =============================================================================

def clean_story_curve(df_story):
    df_story = df_story.replace([np.inf, -np.inf], np.nan).dropna().copy()

    df_story = df_story[abs(df_story["story_restoring_force"]) < 1.0e4]
    df_story = df_story[abs(df_story["story_drift"]) <= 0.08]

    dx = df_story["interstory_disp_rel_gravity_mm"].diff().abs()
    dy = df_story["story_restoring_force"].diff().abs()

    spike_mask = (dx < 1.0e-4) & (dy > 1500.0)
    df_story = df_story[~spike_mask].copy()

    return df_story.reset_index(drop=True)


if len(story_results) > 0:
    story_results_df = pd.DataFrame(story_results)
    story_results_df = story_results_df.replace([np.inf, -np.inf], np.nan).dropna()

    # Preserve every accepted solver step once the protocol first targets
    # 3% roof drift. This includes complete unload/reload traversals through
    # zero; it does not filter rows merely because instantaneous drift is
    # below 3%. Static pushover has no physical time, so step_index is the
    # chronological coordinate.
    number_of_stories = len(story_columns)
    if len(story_results_df) % number_of_stories != 0:
        raise RuntimeError("Full-resolution story history has incomplete step groups")
    story_results_df.insert(
        0,
        "step_index",
        np.repeat(
            np.arange(1, len(story_results_df) // number_of_stories + 1),
            number_of_stories,
        ),
    )
    group_sizes = story_results_df.groupby("step_index")["story"].nunique()
    if not (group_sizes == number_of_stories).all():
        raise RuntimeError("A full-resolution step does not contain every story")
    nonlinear_story_history = story_results_df[
        abs(story_results_df["target_roof_drift"]) >= 0.03 - 1.0e-12
    ].copy()
    nonlinear_story_history["record_type"] = np.where(
        nonlinear_story_history["is_reversal"],
        "roof_target_reversal",
        "accepted_solver_step",
    )
    full_resolution_dir = OUTPUT_DIR / "full_resolution_from_3pct_protocol"
    full_resolution_dir.mkdir(parents=True, exist_ok=True)
    full_resolution_columns = [
        "step_index", "target_id", "target_roof_drift", "story",
        "roof_disp_mm", "roof_drift", "top_node", "bottom_node",
        "interstory_disp_rel_gravity_mm", "story_drift",
        "primary_frame_restoring_force", "pdelta_restoring_force",
        "story_restoring_force", "record_type",
    ]
    write_recorder_csv(
        nonlinear_story_history,
        full_resolution_dir / "all_stories_full_resolution.csv",
        columns=full_resolution_columns,
    )
    for full_story in sorted(story_columns):
        write_recorder_csv(
            nonlinear_story_history[
                nonlinear_story_history["story"] == full_story
            ],
            full_resolution_dir
            / f"story_{full_story}_full_resolution.csv",
            columns=full_resolution_columns,
        )
    export_summary = {
        "selection": "all accepted steps for protocol targets |roof drift| >= 3%",
        "physical_time_available": False,
        "first_step_index": int(nonlinear_story_history["step_index"].min()),
        "last_step_index": int(nonlinear_story_history["step_index"].max()),
        "accepted_steps_exported": int(
            nonlinear_story_history["step_index"].nunique()
        ),
        "rows_exported": int(len(nonlinear_story_history)),
        "rows_per_story": int(
            len(nonlinear_story_history) / number_of_stories
        ),
        "roof_increment_setting_mm": 0.5,
    }
    with (full_resolution_dir / "export_summary.json").open(
        "w", encoding="utf-8"
    ) as output_file:
        json.dump(export_summary, output_file, indent=2)
    print("Full-resolution nonlinear history:", full_resolution_dir)
    print(export_summary)

    story_history_columns = [
        "story",
        "roof_disp_mm",
        "roof_drift",
        "interstory_disp_rel_gravity_mm",
        "story_drift",
        "primary_frame_restoring_force",
        "pdelta_restoring_force",
        "story_restoring_force",
        "record_type",
    ]
    compact_story_frames = []

    for story in sorted(story_columns):
        df_story = story_results_df[story_results_df["story"] == story].copy()
        df_story = clean_story_curve(df_story)

        if len(df_story) == 0:
            print(f"No valid data for Story {story}")
            continue

        compact_story = compact_history(
            df_story,
            displacement_column="interstory_disp_rel_gravity_mm",
            grid_origin=STORY_RECORD_GRID_ORIGIN_MM,
        )
        compact_story_frames.append(compact_story)

        write_recorder_csv(
            compact_story,
            STORY_RESULTS_DIR / f"story_{story}_force_displacement.csv",
            columns=story_history_columns,
        )

        # Plot every accepted analysis point, not the compact CSV export.
        plt.figure(figsize=(7, 5))
        plt.plot(
            df_story["interstory_disp_rel_gravity_mm"],
            df_story["story_restoring_force"],
            "-",
            linewidth=1.2
        )

        plt.axhline(0.0, color="black", linewidth=0.8)
        plt.axvline(0.0, color="black", linewidth=0.8)

        plt.xlabel(f"Story {story} interstory displacement (mm)")
        plt.ylabel(f"Story {story} restoring force")
        plt.title(f"Story {story}")
        plt.grid(True)
        plt.tight_layout()
        plt.savefig(
            STORY_RESULTS_DIR / f"story_{story}_force_displacement_curve.png",
            dpi=300
        )
        plt.show()

    if len(compact_story_frames) > 0:
        compact_story_results = pd.concat(compact_story_frames, ignore_index=True)
        write_recorder_csv(
            compact_story_results,
            STORY_RESULTS_DIR / "story_force_displacement_results.csv",
            columns=story_history_columns,
        )

else:
    print("No story force-displacement points were recorded.")

# =============================================================================
# BACKBONE FROM COMPLETED LOAD REVERSAL POINTS
# =============================================================================

def get_branch_envelope(df_story, sign):
    branch = df_story[df_story["target_roof_drift"] * sign > 0.0].copy()

    if len(branch) == 0:
        return branch

    branch["target_abs_drift"] = abs(branch["target_roof_drift"])

    keep_indices = []

    for amp, grp in branch.groupby("target_abs_drift"):
        idx = grp["story_restoring_force"].abs().idxmax()
        keep_indices.append(idx)

    env = branch.loc[keep_indices].copy()
    env = env.sort_values("target_abs_drift")

    return env


def annotate_envelope(ax, env, side):
    """Label each envelope point with roof drift and its exact x-y values."""
    if len(env) == 0:
        return

    for i, (_, row) in enumerate(env.reset_index(drop=True).iterrows()):
        amp_percent = 100.0 * float(row["target_abs_drift"])
        interstory_disp_mm = float(row["interstory_disp_rel_gravity_mm"])
        restoring_force_kn = float(row["story_restoring_force"])

        if side == "positive":
            xytext = (10, 19 if i % 2 == 0 else -26)
            ha = "left"
            color = "darkred"
        else:
            xytext = (-10, 19 if i % 2 == 0 else -26)
            ha = "right"
            color = "darkblue"

        ax.annotate(
            (
                f"Roof drift = {amp_percent:g}%\n"
                f"Δ = {interstory_disp_mm:.1f} mm\n"
                f"F = {restoring_force_kn:.1f} kN"
            ),
            xy=(interstory_disp_mm, restoring_force_kn),
            xytext=xytext,
            textcoords="offset points",
            fontsize=7.2,
            color=color,
            ha=ha,
            va="center",
            bbox=dict(
                boxstyle="round,pad=0.22",
                facecolor="white",
                edgecolor=color,
                linewidth=0.4,
                alpha=0.88,
            ),
            arrowprops=dict(
                arrowstyle="-",
                color="gray",
                linewidth=0.6,
            ),
        )


if len(base_reversal_results) > 0:
    base_reversal_df = pd.DataFrame(base_reversal_results)
    write_recorder_csv(
        base_reversal_df,
        BACKBONE_DATA_DIR / "base_load_reversal_points.csv",
    )

if len(story_reversal_results) > 0:
    story_reversal_df = pd.DataFrame(story_reversal_results)
    story_reversal_df = story_reversal_df.replace([np.inf, -np.inf], np.nan).dropna()

    # The protocol visits each positive/negative target three times.  Number
    # the completed visits independently for each amplitude and direction.
    story_reversal_df["target_abs_drift"] = story_reversal_df[
        "target_roof_drift"
    ].abs()
    story_reversal_df["direction"] = np.where(
        story_reversal_df["target_roof_drift"] > 0.0,
        "positive",
        "negative",
    )
    story_reversal_df["cycle"] = (
        story_reversal_df
        .groupby(["target_abs_drift", "direction"])
        .cumcount()
        .add(1)
    )

    write_recorder_csv(
        story_reversal_df,
        BACKBONE_DATA_DIR / "story_load_reversal_points.csv",
    )

    for story in sorted(story_columns):
        df_story = story_reversal_df[story_reversal_df["story"] == story].copy()

        if len(df_story) == 0:
            print(f"No reversal data for Story {story}")
            continue

        pos_env = get_branch_envelope(df_story, sign=1.0)
        neg_env = get_branch_envelope(df_story, sign=-1.0)

        write_recorder_csv(
            df_story,
            BACKBONE_DATA_DIR / f"story_{story}_load_reversal_points.csv",
        )

        # -------------------------------------------------------------
        # Load reversal points
        # -------------------------------------------------------------
        fig, ax = plt.subplots(figsize=(8, 6))

        cycle_markers = {1: "o", 2: "s", 3: "^"}
        direction_colors = {"positive": "tab:red", "negative": "tab:blue"}

        for (direction, cycle), points in df_story.groupby(
            ["direction", "cycle"], sort=True
        ):
            ax.plot(
                points["interstory_disp_rel_gravity_mm"],
                points["story_restoring_force"],
                linestyle="None",
                marker=cycle_markers.get(int(cycle), "o"),
                color=direction_colors[direction],
                markersize=5.5,
            )

        legend_handles = [
            Line2D(
                [], [], linestyle="None", marker=cycle_markers[cycle],
                color=direction_colors[direction], markersize=5.5,
                label=f"{direction.title()} direction, cycle {cycle}",
            )
            for direction in ("positive", "negative")
            for cycle in (1, 2, 3)
            if ((df_story["direction"] == direction) &
                (df_story["cycle"] == cycle)).any()
        ]

        ax.axhline(0.0, color="black", linewidth=0.8)
        ax.axvline(0.0, color="black", linewidth=0.8)

        ax.set_xlabel(f"Story {story} interstory displacement (mm)")
        ax.set_ylabel(f"Story {story} restoring force (kN)")
        ax.set_title(f"Story {story} Load Reversal Points")
        ax.grid(True, alpha=0.35)
        ax.legend(handles=legend_handles, fontsize=8, ncol=2)
        fig.tight_layout()
        fig.savefig(
            BACKBONE_CURVES_DIR / f"story_{story}_completed_load_reversal_points.png",
            dpi=300
        )
        plt.show()

        # -------------------------------------------------------------
        # Backbone envelope
        # -------------------------------------------------------------
        fig, ax = plt.subplots(figsize=(11, 8))

        if len(pos_env) > 0:
            ax.plot(
                pos_env["interstory_disp_rel_gravity_mm"],
                pos_env["story_restoring_force"],
                "o-r",
                linewidth=2.0,
                markersize=5,
                label="Positive backbone"
            )
            annotate_envelope(ax, pos_env, "positive")

        if len(neg_env) > 0:
            ax.plot(
                neg_env["interstory_disp_rel_gravity_mm"],
                neg_env["story_restoring_force"],
                "o-b",
                linewidth=2.0,
                markersize=5,
                label="Negative backbone"
            )
            annotate_envelope(ax, neg_env, "negative")

        ax.axhline(0.0, color="black", linewidth=0.8)
        ax.axvline(0.0, color="black", linewidth=0.8)

        ax.set_xlabel(f"Story {story} interstory displacement (mm)")
        ax.set_ylabel(f"Story {story} restoring force (kN)")
        ax.set_title(f"Story {story} Backbone from Completed Reversal Points")
        ax.grid(True, alpha=0.35)
        ax.legend()
        # Leave extra room around the data for the three-line point callouts.
        ax.margins(x=0.12, y=0.16)
        fig.tight_layout(pad=1.4)
        fig.savefig(
            BACKBONE_CURVES_DIR / f"story_{story}_completed_backbone.png",
            dpi=300
        )
        plt.show()

else:
    print("No completed load reversal points were recorded.")
