"""Legacy constants and aliases for shared ID2433 hinge helpers.

Material and rotational-spring implementations live in model_builder.py.
"""

from model_builder import CreateIbarraMaterial, rotSpring2D

# Retained for existing callers of this helper module.
c = 1.0
resStrRatio = 0.05
stiffFactor1 = 11.0
stiffFactor2 = 1.1
periodForRayleighDamping_1 = 1.84
periodForRayleighDamping_2 = 0.34
