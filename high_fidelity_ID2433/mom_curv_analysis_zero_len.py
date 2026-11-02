# -*- coding: utf-8 -*-
"""
Created on Sun Sep 28 01:15:58 2025

@author: chsr1
"""

import openseespy.opensees as op
op.wipe()
op.model('basic','-ndm',2,'-ndf',3)
op.node(1,0,0)
op.node(2,0,0)
op.fix(1,1,1,1)
op.fix(2,0,1,0)
op.uniaxialMaterial('Concrete01',1, -48.2e3, -0.00165 , -9.64e3, -0.033)
op.uniaxialMaterial('Steel01',2, 600, 200000    , 0.003)
op.uniaxialMaterial('Concrete01',3,- 75.97, -0.00641 ,-15.19 ,-0.01282)
#section('RCSection2d', secTag, coreMatTag, coverMatTag, steelMatTag, d, b, cover_depth, Atop, Abot, Aside, Nfcore, Nfcover, Nfs)
op.section('RCSection2d',1 , 3 , 1 , 2, 550 , 400, 40, 1383.17, 1383.17, 1607.68, 20 , 4, 8)
#element('zeroLengthSection', eleTag, *eleNodes, secTag, <'-orient', *vecx, *vecyp>, <'-doRayleigh', rFlag>)
op.element("zeroLengthSection",1, 1, 2, 1, 1)
op.timeSeries('Constant', 1)
