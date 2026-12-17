"""Unit conversion constants for ACI 318-19.

These constants convert between US customary units and SI units as used
in ACI 318-19: Building Code Requirements for Structural Concrete.
"""

# Exact definitions of the international inch and pound-force.
IN_TO_MM = 25.4
FT_TO_MM = 12 * IN_TO_MM
MM_TO_IN = 1 / IN_TO_MM
MM_TO_FT = 1 / FT_TO_MM
LBF_TO_N = 0.45359237 * 9.80665
KIP_TO_N = 1000 * LBF_TO_N
N_TO_LBF = 1 / LBF_TO_N
N_TO_KIP = 1 / KIP_TO_N
PSI_TO_MPA = LBF_TO_N / IN_TO_MM**2
KSI_TO_MPA = 1000 * PSI_TO_MPA
MPA_TO_PSI = 1 / PSI_TO_MPA
MPA_TO_KSI = 1 / KSI_TO_MPA
PSF_TO_PA = LBF_TO_N / (FT_TO_MM / 1000) ** 2
PSF_TO_KPA = PSF_TO_PA / 1000
PCF_TO_KGM3 = 0.45359237 / (FT_TO_MM / 1000) ** 3
KGM3_TO_PCF = 1 / PCF_TO_KGM3
