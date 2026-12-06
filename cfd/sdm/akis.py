"""SDM M 0.6 serbest akışı (NASA TM-86717): M 0.6, MAC'e göre Re 0.885 milyon (c 0.0862 m, SDM-S), durgun sıcaklık 529.4 °R.
Gaz sabitleri thermophysicalProperties ile aynı (Cp 1005, molar kütle 28.9); viskozite Sutherland ile statik sıcaklıkta,
yoğunluk Re'yi tutturur. Türbülans şiddeti %0.5 ve viskozite oranı 5 varsayım (SST); Spalart-Allmaras için nuTilda = 3 ν.
Çıktı: sablon/system/akis.
Kullanım: python -I akis.py"""
import math
import os
import sys

sys.stdout.reconfigure(encoding='utf-8')
M, RE, C, TT = 0.6, 0.885e6, 0.0862, 529.4 / 1.8
CP, MW = 1005.0, 28.9
TU, NUT_NU = 0.005, 5.0

R = 8314.47 / MW
G = CP / (CP - R)
T = TT / (1 + (G - 1) / 2 * M ** 2)
MU = 1.458e-6 * T ** 1.5 / (T + 110.4)
U = M * math.sqrt(G * R * T)
RHO = RE * MU / (U * C)
P = RHO * R * T
K = 1.5 * (TU * U) ** 2
OMEGA = K / (NUT_NU * MU / RHO)
Q = 0.5 * RHO * U ** 2

deger = {'Umag': U, 'pInf': P, 'Tinf': T, 'mu': MU, 'rhoInf': RHO, 'qInf': Q, 'kInf': K, 'omegaInf': OMEGA,
         'nuTildaInf': 3 * MU / RHO}
yol = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sablon', 'system', 'akis')
with open(yol, 'w', newline='\n') as f:
    f.write('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       dictionary;\n    object      akis;\n}\n\n')
    f.write(f'// akis.py: M {M}, Re {RE:.4g} (c {C} m), Tt {TT:.3f} K, gamma {G:.5f}, R {R:.3f}\n')
    for ad, d in deger.items():
        f.write(f'{ad:10s} {d:.8g};\n')
print('\n'.join(f'{ad} = {d:.6g}' for ad, d in deger.items()), f'\nq = {Q / 47.880259:.2f} psf (TM-86717 veri sayfası 368.01)')
