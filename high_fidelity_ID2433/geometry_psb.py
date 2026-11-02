# -*- coding: utf-8 -*-
"""
Created on Sun Sep 14 14:00:35 2025

@author: chsr1
"""

import openseespy.opensees as op
import matplotlib.pyplot as plt
import pandas as pd

op.wipe()
# units : KN,mm,seconds

op.model('basic', '-ndm', 2, '-ndf', 3)
df= pd.read_excel("mander_model_confined_concrete.xlsx", sheet_name = "Sheet6", header=3)
df = df[df['absicca(x)'].notna()]
df = df[df['node'].notna()]
df_slice = df.iloc[0:28]
for i, row in df_slice.iterrows():
    node = int(row["node"])
    x_co = int(row["absicca(x)"])
    y_co = int(row["ordinate(y)"])
    op.node(node,x_co,y_co,) # temp
    print(f"defined node : ID={node,x_co,y_co}")
op.fix(1,1,1,1)
op.fix(2,1,1,1)
op.fix(3,1,1,1)
op.fix(4,1,1,1)
master_node_1 = 11
floor1_nodes = [21, 31, 41]
for node in floor1_nodes:
    op.equalDOF( master_node_1, node,1)

# Floor 2
master_node_2 = 12
floor2_nodes = [22, 32, 42]
for node in floor2_nodes:
    op.equalDOF( master_node_2, node,1)

# Floor 3
master_node_3 = 13
floor3_nodes = [23, 33, 43]
for node in floor3_nodes:
    op.equalDOF( master_node_3, node,1)

# Floor 4
master_node_4 = 14
floor4_nodes = [24, 34, 44]
for node in floor4_nodes:
    op.equalDOF( master_node_4, node,1)

# Floor 5
master_node_5 = 15
floor5_nodes = [25, 35, 45]
for node in floor5_nodes:
    op.equalDOF( master_node_5, node,1)
# unconfined concrete
#uniaxialMaterial('Concrete01', matTag, fpc, epsc0, fpcu, epsU) 
op.uniaxialMaterial('Concrete01',1, -0.0482, -0.002, -0.00964, -0.02)
#stee
#uniaxialMaterial('Steel01', matTag, Fy, E0, b, a1, a2, a3, a4)
op.uniaxialMaterial('Steel01',2, 0.600, 2e2  , 0.003)

#DEFINING MATERIAL SECTIONS TO COULMNS
df= pd.read_excel("mander_model_confined_concrete.xlsx", sheet_name = "Sheet2", header=1)
df_slice = df.iloc[0:22]
for i, row in df_slice.iterrows():
     matTag = int(row["mat_tag"])
     fcc   = float(row["fcc"]) #kgmm^-1 s^-2
     epsc0 = float(row["epscc"])
     fpcu  = float(row["fcu"]) #kgmm^-1 s^-2
     epsU  = float(row["crushing_strain"])
     elasticmodulus= (2*fcc)/epsc0
     op.uniaxialMaterial('Concrete01', matTag, -(fcc), (epsc0), (fpcu), (epsU))
     print(f"Defined Concrete01 materialtag: ID={matTag},fcc={fcc:.2f},epsc0={epsc0}")
     print(f"elasticmodulus_coreconcrete={elasticmodulus}")
#DEFINING SECTION FOR COLUMNS
df= pd.read_excel("mander_model_confined_concrete.xlsx", sheet_name = "Sheet2",header=1)
df_slice=df.iloc[0:22]
for i, row in df_slice.iterrows():
    d=int(row["d"])
    b=int(row["b"])
    corematTag = int(row["mat_tag"])
    top_bars= int(row["top_bars"])
    A_top=int(row["Atop"])
    side_bars=int(row["side_bars"])
    A_side= int(row["Aside"])
    secTag=int(row["SectionTag"])
    
    
    # defining core section
    op.section('Fiber',secTag, '-GJ', 1.0e10)
    op.patch('rect',corematTag,20,2,-((b/2) - 40), -((d/2)-40),((b/2) - 40), ((d/2)-40) )
    # defining cover concrete
    op.patch('rect', 1, 20, 2, -b/2, d/2-40, b/2, d/2) # top cover
    op.patch('rect', 1, 20, 2, -b/2, -d/2, b/2, -d/2+40 ) # bottom cover
    op.patch('rect', 1, 4,  2 ,-b/2 , 40-d/2, 40-(b/2) , (d/2)-40) # left cover
    op.patch('rect', 1, 4, 2, b/2-40 ,40- d/2, b/2, -d/2-40 ) # right cover
    
    print(f"defined the concrete section:coremat_tag={corematTag},section_tag={secTag},d={d},b={b}")
    #defining steel fibres
    #for top bars
    op.layer('straight',2,top_bars,A_top,(-b/2)+40, (d/2)-40, (b/2)-40, (d/2)-40)
    #for bottom bars
    op.layer('straight',2, top_bars, A_top,(-b/2)+40, (-d/2)+40, (b/2)-40, (-d/2)+40 )
    # for side bars
    op.layer('straight',2, side_bars, A_side, (-b/2)+40, (d/2)-100, (-b/2)+40, (-d/2)+100)
    
    op.layer('straight',2,side_bars,A_side, (b/2)-40, (d/2)-100, (b/2)-40, (-d/2)+100)
    print(f"defined steel fibres: steel bar area={A_top:.2f},{A_side:.2f}")

#defining sections for beams

df= pd.read_excel("mander_model_confined_concrete.xlsx", sheet_name = "Sheet5",header=0)
df = df[df['sectiontag'].notna()] 
df_slice=df.iloc[0:16]
for i, row in df_slice.iterrows():
    d=int(row["d"])
    b=int(row["b"])
    A_bot= float(row["Abot"])
    bot_bars= int(row["bot_bars"])
    A_top= float(row["Atop"])
    top_bars=int(row["top_bars"])
    secTag= int(row["sectiontag"])
    nfx=10
    nfy=10
    
    op.section('Fiber',secTag, '-GJ', 1.0e10)
    #defining the concrete patch
    op.patch('rect',1,nfx,nfy, -b/2, -d/2, b/2 , d/2)
    #defining steel layers
    #defining top layer
    op.layer('straight',2,top_bars,A_top, -b/2 + 25, d/2-25, b/2-25, d/2-25 )
    #defining the bottom layer
    op.layer('straight',2, bot_bars,A_bot, -b/2 + 25, -d/2+25, b/2-25, -d/2+25) 
    print(f"defined sections for beams: sectag={secTag}, areaofsteel={A_bot:.2f},{A_top:.2f}")


op.geomTransf('PDelta',1)
op.geomTransf('Linear',2)

# DEFINING ELEMENTS
df= pd.read_excel("mander_model_confined_concrete.xlsx", sheet_name = "Sheet3",header=0)
df_slice=df.iloc[0:36]
for i, row in df_slice.iterrows():
    eleTag= int(row["eleTag"])
    secTag= int(row["secTag"])
    node1 =  int(row["node1"])
    node2 = int(row["node2"])
    eleType = str(row["Beam_or_column"])
    if eleType == 'Beam':
        op.element('nonlinearBeamColumn', eleTag, node1,node2, 10, secTag, 2, 'Lobatto')
    elif eleType == 'Column':
        op.element('nonlinearBeamColumn', eleTag, node1,node2, 10, secTag, 1, 'Lobatto')
    print(f"element define: ID={eleTag,secTag,node1,node2}, type={eleType}")

  
df= pd.read_excel("mander_model_confined_concrete.xlsx", sheet_name = "Sheet4",header=2)
df = df[df['node'].notna()]
df_slice=df.iloc[0:20]
for i, row in df_slice.iterrows():
    node  = int(row["node"])
    mass = float(row["mass on each node(KN/mms^2)"])
    op.mass(node , mass, mass)
    print(f"assinged_mass to node : ID={node},node{node} mass={mass:.2f}KN/mms^2")
    
op.timeSeries("Linear",1)
op.pattern('Plain', 1, 1)

df= pd.read_excel("mander_model_confined_concrete.xlsx", sheet_name = "Sheet4",header=2)
df = df[df['node'].notna()]
df_slice=df.iloc[0:20]
for i, row in df_slice.iterrows():
    node  = int(row["node"])
    load_  = float(row["load on node(KN)"])
    op.load(node, 0.0, load_, 0.0)
    print(f"gravity_loadassigned: ID={node},force={load_:.0f} KN ")
# Create the system of equation, a sparse solver with partial pivoting
op.system('BandGeneral')

# Create the constraint handler, the transformation method
op.constraints('Transformation')

# Create the DOF numberer, the reverse Cuthill-McKee algorithm
op.numberer('RCM')

# Create the convergence test, the norm of the residual with a tolerance of
# 1e-12 and a max number of iterations of 10
op.test('NormDispIncr', 1.0e-2, 25, 3)

# Create the solution algorithm, a Newton-Raphson algorithm
op.algorithm('Newton','-initial')

# Create the integration scheme, the LoadControl scheme using steps of 0.1
op.integrator('LoadControl', 0.1)

op.recorder('Node', '-file', 'node_reaction.out', '-time', '-node', 1, 2, 3, 4, '-dof', 1, 2, 3, 'reaction')

op.analysis('Static')
op.analyze(10)

R1 = op.nodeReaction(1,2)
R2 = op.nodeReaction(2,2)
R3 = op.nodeReaction(3,2)
R4 = op.nodeReaction(4,2)

print("reaction at node 1 in y direction: ",R1)
print("reaction at node 2 in y direction: ",R2)
print("reaction at node 3 in y direction: ",R3)
print("reaction at node 4 in y direction: ",R4)

numEigen = 10
λ_values = op.eigen(numEigen)             # λ1, λ2
ω_values = [λ**0.5 for λ in λ_values]     #  (rad/sec)
f_values = [ω/(2*3.14) for ω in ω_values]  # hz
T_values = [1/f for f in f_values]

print("Natural periods (s):", [f"{T:.3f}" for T in T_values])
print("Angular frequencies (rad/s):", [f"{ω:.3f}" for ω in ω_values])
print("Natural frequencies (Hz):", [f"{f:.3f}" for f in f_values])

nodes_list={1,11,12,13,14,15}
mode_shapes = {}  # mode_shapes[mode][node] = (Ux, Uy, Rz)
for m in range(1,4):   
    mode_shapes[m] = {}
    print('modeshape:',m)
    for n in nodes_list:
        vec = op.nodeEigenvector(n, m)   
        mode_shapes[m][n] = tuple(vec)
        print('vec: ',vec)








