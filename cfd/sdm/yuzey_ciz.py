"""Gövde yüzeyi tanı çizimi: sonuc/<vaka>/yuzey/govde.vtk (yuzeyOrnek: p ve duvar kayma gerilmesi, eski tip ASCII VTK).
Yukarı bakan yüzler (n_z > 0.3) üstten: Cp = (p - p∞)/q ve ters akış (kayma gerilmesinin x bileşeni burna doğru);
bileşen başına CN, CA ve Cm katkısı (basınç ve sürtünme, gövde ekseni). Çıktı: sonuc/<vaka>/yuzey/ust.png. Kullanım: python -I yuzey_ciz.py <vaka>"""
import os
import re
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont

sys.stdout.reconfigure(encoding='utf-8')
BURADA = os.path.dirname(os.path.abspath(__file__))
akis = open(os.path.join(BURADA, 'sablon', 'system', 'akis'), encoding='utf-8').read()
Q, P = (float(re.search(rf'{a}\s+(\S+);', akis).group(1)) for a in ('qInf', 'pInf'))
S, C = 0.1238 * 0.375 ** 2, 0.0862   # katsayi.py ile aynı
X0 = float(re.search(r'CofR\s+\((\S+)', open(os.path.join(BURADA, 'sablon', 'system', 'controlDict')).read()).group(1))
klasor = os.path.join(BURADA, 'sonuc', sys.argv[1], 'yuzey')
t = open(os.path.join(klasor, 'govde.vtk')).read().split()


def blok(anahtar, adet, sonra=0):
    i = t.index(anahtar, sonra)
    return i, np.array(t[i + adet[0]:i + adet[0] + adet[1]], float)


i = t.index('POINTS')
n = int(t[i + 1])
nok = np.array(t[i + 3:i + 3 + 3 * n], float).reshape(-1, 3)
i = t.index('POLYGONS')
m, k = int(t[i + 1]), i + 3
yuz = []
for _ in range(m):
    c = int(t[k])
    yuz.append(np.array(t[k + 1:k + 1 + c], int))
    k += c + 1
i = t.index('p', k)
p = np.array(t[i + 4:i + 4 + m], float)
i = t.index('wallShearStress', i)
tau = np.array(t[i + 4:i + 4 + 3 * m], float).reshape(-1, 3)

# Newell alan vektörü: OpenFOAM yama yüzü akış alanından dışarı, yani gövdeye bakar; gövdeden dışarıya çevrilir
Sf = -np.array([0.5 * np.cross(nok[f], np.roll(nok[f], -1, axis=0)).sum(axis=0) for f in yuz])
mrk = np.array([nok[f].mean(axis=0) for f in yuz])
A = np.linalg.norm(Sf, axis=1)
nrm = Sf / A[:, None]
Cp = (p - P) / Q
print(f'yüz {m}, alan {A.sum():.6f} m²; Cp {Cp.min():.3f} .. {Cp.max():.3f}; burun (x < 0.05) ileri kayma oranı '
      f'{(tau[mrk[:, 0] < 0.05, 0] > 0).mean():.3f}')

# Bileşen başına katkı, basınç ve sürtünme (gövdeye etkiyen sürtünme -τ A); moment merkezi CofR; yarım modelde iki katı
F = (-(p - P)[:, None] * Sf - tau * A[:, None]) * (2 if 'yarim' in sys.argv[1] else 1)
x, y, z = mrk.T
My = z * F[:, 0] - (x - X0) * F[:, 2]
R = 5.303 / 2 * 0.0254 * 0.375
bolge = {
    'kanat+LEX (|y| > R, x < 0.27)': (np.abs(y) > R * 1.02) & (x < 0.27) & (np.abs(z) < 0.02),
    'yatay kuyruk (|y| > R, x ≥ 0.27)': (np.abs(y) > R * 1.02) & (x >= 0.27) & (z < 0.02),
    'dikey kuyruk (z > R)': (z > R * 1.02) & (x > 0.25),
}
kalan = ~np.any(list(bolge.values()), axis=0)
bolge['gövde, moment merkezi önü'] = kalan & (x < X0)
bolge['gövde, moment merkezi arkası'] = kalan & (x >= X0)
bolge['toplam'] = np.ones(m, bool)
for ad, mk in bolge.items():
    print(f'{ad:34s} CN {F[mk, 2].sum() / (Q * S):+.4f}  CA {F[mk, 0].sum() / (Q * S):+.4f}  '
          f'Cm {My[mk].sum() / (Q * S * C):+.4f}  alan {A[mk].sum() * 1e4:7.2f} cm²')

CP0, CP1, OL = -1.6, 0.6, 3000   # renk aralığı, piksel/m


def renk(c):
    """Cp -> mavi (emme) - beyaz (0) - kırmızı (durma noktası)."""
    if c < 0:
        s = min(c / CP0, 1)
        return tuple(int(255 * (1 - s) + v * s) for v in (33, 102, 172))
    s = min(c / CP1, 1)
    return tuple(int(255 * (1 - s) + v * s) for v in (178, 24, 43))


ust = nrm[:, 2] > 0.3
geri = tau[:, 0] > 0   # wallShearStress akışa ters işaretli: bağlı akışlı burunda bütün yüzlerde τx < 0
G, H = int(0.38 * OL), int(0.25 * OL)
resim = Image.new('RGB', (2 * G + 30, H + 70), 'white')
ciz = ImageDraw.Draw(resim)
for f, u, c, g in zip(yuz, ust, Cp, geri):
    if u:
        xy = [(10 + px * OL, 40 + (0.125 - py) * OL) for px, py in nok[f][:, :2]]   # sağ kanat altta
        ciz.polygon(xy, fill=renk(c))
        ciz.polygon([(a + G + 10, b) for a, b in xy], fill=(214, 40, 40) if g else (205, 205, 205))
yazi = ImageFont.truetype('arial.ttf', 18)   # varsayılan yazı tipinde Türkçe harf yok
ciz.text((10, 8), f'{sys.argv[1]}: üst yüzey Cp ({CP0} mavi .. 0 beyaz .. {CP1} kırmızı)', fill='black', font=yazi)
ciz.text((G + 20, 8), 'ters akış: kırmızı (duvarda akış burna doğru); burun solda', fill='black', font=yazi)
for i in range(200):   # renk çubuğu
    ciz.line([(10 + i, H + 50), (10 + i, H + 62)], fill=renk(CP0 + (CP1 - CP0) * i / 199))
resim.save(os.path.join(klasor, 'ust.png'))
print('yazıldı', os.path.join(klasor, 'ust.png'))
