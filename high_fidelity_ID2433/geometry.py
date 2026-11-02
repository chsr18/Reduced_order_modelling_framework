# -*- coding: utf-8 -*-
"""Build and inspect the SAME model used by pushover and time-history drivers.

Material, section and element definitions live in model_builder.py. Refer to
PUSHOVER_NOTES.md for their physical assumptions and validation limits.
"""
import model_builder as mb

model = mb.build_model(verbose=True)
node_coords = model['node_coords']
base_nodes = model['base_nodes']
base_y = model['base_y']
floor_master_nodes = model['floor_master_nodes']
mode_shapes = model['shapes']
T_values = model['period']
f_values = model['freq']
nodes_list = [base_nodes[0], *floor_master_nodes]
print('Gravity base reaction (kN):', sum(model['reactions'].values()))
print('Periods (s):', T_values)
