# -*- coding: utf-8 -*-
"""Build the ID2433 OpenSees model and complete its gravity analysis.

This is the shared structural definition used by cyclic pushover, backbone
extraction, modal-pattern calculations and nonlinear time-history analysis.
Importing the module has no side effects. Call
:func:`build_intermediate_fidelity_model` to leave the gravity-loaded OpenSees
domain ready for the next analysis.
"""

import math
from pathlib import Path

import openseespy.opensees as op


__all__ = [
    "build_intermediate_fidelity_model",
    "build_model",
    "create_intermediate_fidelity_model",
]


# Shared hinge helpers live here so the model only depends on OpenSeesPy.
_C = 1.0
_RESIDUAL_STRENGTH_RATIO = 0.05
_STIFFNESS_FACTOR = 11.0
# Energy capacity factor (rad) used to switch OFF the accelerated-reloading (A) and
# unloading-stiffness (K) deterioration modes of IMKPeakOriented. It must not be 0:
# OpenSees 3.7.1.2 computes beta = Ei / (Lamda*Fy - E_used) with no zero guard, so
# with Lamda = 0 an elastic hinge (E_used = round-off ~1e-10) can get beta >> 1 at a
# reversal and "fail" (moment -> 0). Seen 2026-11-14: hinge 302031 at 0.24 My lost
# 327 008 kN mm in RSN1111 NIS090 at 0.50 g, t = 8.46 s, and Newton stalled for good.
# With 1e9, beta ~ 1e-9 per excursion (mode effectively off); levels without the
# bug gave identical drifts to 4 decimals. Until 2026-11-14 these were 0.0.
_LAMBDA_OFF = 1.0e9


def CreateIbarraMaterial(
    matTag,
    EIeff,
    myPos,
    myNeg,
    mcOverMy,
    thetaCapPos,
    thetaCapNeg,
    thetaPC,
    lambda_,
    eleLength,
):
    """Create the same IMKPeakOriented material used by the original model."""
    K0 = _STIFFNESS_FACTOR * ((6 * EIeff) / eleLength)
    thetaPpos = abs(thetaCapPos)
    thetaPneg = abs(thetaCapNeg)
    thetaPCpos = abs(thetaPC)
    thetaPCneg = thetaPC
    Fy_pos = abs(myPos)
    Fy_neg = abs(myNeg)
    thetaUpos = thetaPpos + thetaPCpos + Fy_pos / K0
    thetaUneg = thetaPneg + thetaPCneg + Fy_neg / K0
    Lamda_S = lambda_ * _STIFFNESS_FACTOR
    Lamda_C = lambda_ * _STIFFNESS_FACTOR

    op.uniaxialMaterial(
        'IMKPeakOriented', matTag, K0,
        thetaPpos, thetaPCpos, thetaUpos, Fy_pos, mcOverMy,
        _RESIDUAL_STRENGTH_RATIO,
        thetaPneg, thetaPCneg, thetaUneg, Fy_neg, mcOverMy,
        _RESIDUAL_STRENGTH_RATIO,
        Lamda_S, Lamda_C, _LAMBDA_OFF, _LAMBDA_OFF,   # Lamda_A, Lamda_K off
        _C, _C, _C, _C, 1, 1,
    )


def rotSpring2D(eleID, nodeR, nodeC, matID):
    """Create the same 2D zero-length rotational spring as the original."""
    op.element('zeroLength', eleID, nodeR, nodeC, '-mat', matID, '-dir', 3)
    op.equalDOF(nodeR, nodeC, 1, 2)


def build_intermediate_fidelity_model(gravity_results_dir=None):
    """Build ID2433, run gravity, and leave the loaded model ready for analysis.

    Parameters
    ----------
    gravity_results_dir : str or pathlib.Path, optional
        Directory for the gravity recorder files.  By default, files are written
        beside this module under ``model_builder_results/gravity``.

    Returns
    -------
    dict
        Gravity status and response values.  The OpenSees domain remains active,
        gravity loads are held constant at time zero, and analysis objects are
        cleared so the caller can configure the next analysis.
    """
    if gravity_results_dir is None:
        gravity_dir = (
            Path(__file__).resolve().parent
            / "model_builder_results"
            / "gravity"
        )
    else:
        gravity_dir = Path(gravity_results_dir)
    gravity_dir.mkdir(parents=True, exist_ok=True)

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
    # Free faces (no beam or column attached: left face of column line 1, right face
    # of line 4, top face of the roof joints) use material tag 0, which Joint2D treats
    # as a rigid connection: the face rotation equals the panel rotation. They used the
    # soft elastic material 49999 until 2026-11-13; those massless face rotations could
    # spin (0.01 -> 1.3 rad at 1.3 % drift, RSN752 CAP090 0.30 g) and stop the analysis.
    # The converged answer is the same (no moment on a free face); periods unchanged.
    
    lrgDsp = 0
    
    # Level 206
    op.element('Joint2D', 40601, 206011, 206012, 206013, 206014, 206015, 305011, 206011, 0, 0, 40601, lrgDsp)
    op.element('Joint2D', 40602, 206021, 206022, 206023, 206024, 206025, 305021, 206021, 0, 206012, 40602, lrgDsp)
    op.element('Joint2D', 40603, 206031, 206032, 206033, 206034, 206035, 305031, 206031, 0, 206022, 40603, lrgDsp)
    op.element('Joint2D', 40604, 206041, 206042, 206043, 206044, 206045, 305041, 0, 0, 206032, 40604, lrgDsp)
    
    op.element('Joint2D', 40501, 205011, 205012, 205013, 205014, 205015, 304011, 205011, 305011, 0, 40501, lrgDsp)
    op.element('Joint2D', 40502, 205021, 205022, 205023, 205024, 205025, 304021, 205021, 305021, 205012, 40502, lrgDsp)
    op.element('Joint2D', 40503, 205031, 205032, 205033, 205034, 205035, 304031, 205031, 305031, 205022, 40503, lrgDsp)
    op.element('Joint2D', 40504, 205041, 205042, 205043, 205044, 205045, 304041,  0, 305041, 205032, 40504, lrgDsp)
    
    op.element('Joint2D', 40401, 204011, 204012, 204013, 204014, 204015, 303011, 204011, 304011, 0, 40401, lrgDsp)
    op.element('Joint2D', 40402, 204021, 204022, 204023, 204024, 204025, 303021, 204021, 304021, 204012, 40402, lrgDsp)
    op.element('Joint2D', 40403, 204031, 204032, 204033, 204034, 204035, 303031, 204031, 304031, 204022, 40403, lrgDsp)
    op.element('Joint2D', 40404, 204041, 204042, 204043, 204044, 204045, 303041, 0, 304041, 204032, 40404, lrgDsp)
    
    op.element('Joint2D', 40301, 203011, 203012, 203013, 203014, 203015, 302011, 203011, 303011, 0, 40301, lrgDsp)
    op.element('Joint2D', 40302, 203021, 203022, 203023, 203024, 203025, 302021, 203021, 303021, 203012, 40302, lrgDsp)
    op.element('Joint2D', 40303, 203031, 203032, 203033, 203034, 203035, 302031, 203031, 303031, 203022, 40303, lrgDsp)
    op.element('Joint2D', 40304, 203041, 203042, 203043, 203044, 203045, 302041, 0, 303041, 203032, 40304, lrgDsp)
    
    op.element('Joint2D', 40201, 202011, 202012, 202013, 202014, 202015, 301011, 202011, 302011, 0, 40201, lrgDsp)
    op.element('Joint2D', 40202, 202021, 202022, 202023, 202024, 202025, 301021, 202021, 302021, 202012, 40202, lrgDsp)
    op.element('Joint2D', 40203, 202031, 202032, 202033, 202034, 202035, 301031, 202031, 302031, 202022, 40203, lrgDsp)
    op.element('Joint2D', 40204, 202041, 202042, 202043, 202044, 202045, 301041, 0, 302041, 202032, 40204, lrgDsp)
    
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
    
    # op.recorder('Element', '-file', str(gravity_dir / 'base_column_forces.out'), '-time', '-ele', 30101, 30102, 30103, 30104, 'globalForce')
    
    # The base rotational-spring force file is intentionally not recorded.  The
    # compact base-reaction file below is the gravity check retained for this run.
    op.recorder(
        'Node', '-file', str(gravity_dir / 'support_reactions.out'),
        '-time', '-node', 201013, 201023, 201033, 201043, 301,
        '-dof', 1, 2, 'reaction'
    )
    op.recorder(
        'Node', '-file', str(gravity_dir / 'roof_displacement.out'),
        '-closeOnWrite', '-node', 206013, '-dof', 1, 'disp'
    )
    
    op.analysis('Static')
    
    # Perform gravity analysis (5 steps)
    ok = op.analyze(10)
    
    # Error handling
    if ok != 0:
        print("*** Gravity Load application failed!!!")
        raise Exception("ERROR - stop analysis")
    
    # Gravity recorders must not continue writing during cyclic pushover.
    op.remove('recorders')
    
    ctrlNode = 206013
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

    # Use the same floor nodes that receive the cyclic lateral loads. Eigenvector
    # signs are arbitrary, so orient mode 1 to make the roof X component positive.
    mode_shape_nodes = (202043, 203043, 204043, 205043, 206043)
    raw_first_mode_shape = {
        node: tuple(op.nodeEigenvector(node, 1))
        for node in mode_shape_nodes
    }
    roof_mode_x = raw_first_mode_shape[mode_shape_nodes[-1]][0]
    if abs(roof_mode_x) < 1.0e-12:
        raise ValueError("First-mode roof X component is zero; cannot normalize it.")

    mode_sign = 1.0 if roof_mode_x > 0.0 else -1.0
    first_mode_shape = {
        node: tuple(mode_sign * component for component in vector)
        for node, vector in raw_first_mode_shape.items()
    }
    first_mode_shape_x_normalized = {
        node: vector[0] / first_mode_shape[mode_shape_nodes[-1]][0]
        for node, vector in first_mode_shape.items()
    }

    # Total translational mass at each storey. These masses are returned so the
    # caller can form the standard first-mode force pattern F_i proportional to
    # m_i * phi_i rather than using the mode-shape ordinates alone.
    mass_node_offsets = (11, 12, 13, 14, 21, 22, 23, 24,
                         31, 32, 33, 34, 41, 42, 43, 44)
    storey_mass_x = {
        node: sum(
            op.nodeMass((node // 1000) * 1000 + offset, 1)
            for offset in mass_node_offsets
        )
        for node in mode_shape_nodes
    }

    print("First mode shape (roof-normalized with positive roof X):")
    for node in mode_shape_nodes:
        ux, uy, rz = first_mode_shape[node]
        print(
            f"  Node {node}: Ux={ux:.6f}, Uy={uy:.6f}, Rz={rz:.6e}, "
            f"normalized Ux={first_mode_shape_x_normalized[node]:.6f}"
        )
            
    print("Natural periods (s):", [f"{T:.3f}" for T in T_values])
    print("Angular frequencies (rad/s):", [f"{ω:.3f}" for ω in ω_values])
    print("Natural frequencies (Hz):", [f"{f:.3f}" for f in f_values])
    
    op.loadConst('-time', 0.0)
    op.wipeAnalysis()

    return {
        "gravity_ok": ok,
        "gravity_displacement_x": u_grav,
        "reaction_node_201013_y": R_1,
        "column_axial_forces": (R1, R2, R3, R4),
        "eigenvalues": tuple(λ_values),
        "angular_frequencies": tuple(ω_values),
        "frequencies_hz": tuple(f_values),
        "natural_periods_s": tuple(T_values),
        "first_mode_shape": first_mode_shape,
        "first_mode_shape_x_normalized": first_mode_shape_x_normalized,
        "storey_mass_x": storey_mass_x,
        "gravity_results_dir": gravity_dir,
    }


# Compatibility names point to the same function; there is one model definition.
build_model = build_intermediate_fidelity_model
create_intermediate_fidelity_model = build_intermediate_fidelity_model
