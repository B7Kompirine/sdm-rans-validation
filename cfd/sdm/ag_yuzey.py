"""Ağ yüzeyinin geometriye sadakati: sonuc/<vaka>/yuzey/govde.vtk (yuzeyOrnek) yüzlerinin merkezlerinden STL'ye (sablon/
constant/triSurface/sdm_s.stl) tam nokta-üçgen uzaklığı; kanatta orta yüzey kayması (kamburluk): aynı (x, y) kutusundaki
üst ve alt yüzey z ortalaması, STL'de sıfır. Bölge başına özet ve üstten uzaklık haritası (sonuc/<vaka>/yuzey/sadakat.png).
Kullanım: python -I ag_yuzey.py <vaka>"""
import os
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.spatial import cKDTree

sys.stdout.reconfigure(encoding='utf-8')
BURADA = os.path.dirname(os.path.abspath(__file__))
klasor = os.path.join(BURADA, 'sonuc', sys.argv[1], 'yuzey')

# STL (ASCII, iki katı)
v = [list(map(float, s.split()[1:])) for s in open(os.path.join(BURADA, 'sablon', 'constant', 'triSurface', 'sdm_s.stl'))
     if s.lstrip().startswith('vertex')]
T = np.array(v).reshape(-1, 3, 3)

# VTK yüzleri
t = open(os.path.join(klasor, 'govde.vtk')).read().split()
i = t.index('POINTS')
nok = np.array(t[i + 3:i + 3 + 3 * int(t[i + 1])], float).reshape(-1, 3)
i = t.index('POLYGONS')
m, k, yuz = int(t[i + 1]), i + 3, []
for _ in range(m):
    c = int(t[k])
    yuz.append(np.array(t[k + 1:k + 1 + c], int))
    k += c + 1
mrk = np.array([nok[f].mean(axis=0) for f in yuz])
Sf = -np.array([0.5 * np.cross(nok[f], np.roll(nok[f], -1, axis=0)).sum(axis=0) for f in yuz])   # gövdeden dışarı
A = np.linalg.norm(Sf, axis=1)
nrm = Sf / A[:, None]


def uzaklik(p, tri):
    """Noktadan üçgene tam uzaklık (Ericson, Real-Time Collision Detection 5.1.5), vektörel."""
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1)
    bp = p - b
    d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1)
    cp = p - c
    d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    den = np.where(va + vb + vc == 0, 1e-300, va + vb + vc)
    v_, w_ = vb / den, vc / den
    q = a + ab * v_[:, None] + ac * w_[:, None]   # iç bölge
    for kosul, deger in (
            ((d1 <= 0) & (d2 <= 0), a), ((d3 >= 0) & (d4 <= d3), b), ((d6 >= 0) & (d5 <= d6), c),
            ((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + ab * (d1 / np.where(d1 - d3 == 0, 1e-300, d1 - d3))[:, None]),
            ((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + ac * (d2 / np.where(d2 - d6 == 0, 1e-300, d2 - d6))[:, None]),
            ((va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0),
             b + (c - b) * ((d4 - d3) / np.where((d4 - d3) + (d5 - d6) == 0, 1e-300, (d4 - d3) + (d5 - d6)))[:, None])):
        q = np.where(kosul[:, None], deger, q)
    return np.linalg.norm(p - q, axis=1)


agac = cKDTree(T.mean(axis=1))
_, aday = agac.query(mrk, k=12)
d = np.min([uzaklik(mrk, T[aday[:, j]]) for j in range(aday.shape[1])], axis=0)

x, y, z = mrk.T
R = 5.303 / 2 * 0.0254 * 0.375
bolge = {
    'kanat iç (R < |y| < 0.07)': (np.abs(y) > R * 1.05) & (np.abs(y) < 0.07) & (x < 0.27) & (np.abs(z) < 0.01),
    'kanat dış (|y| > 0.07)': (np.abs(y) >= 0.07) & (x < 0.27) & (np.abs(z) < 0.01),
    'yatay kuyruk': (np.abs(y) > R * 1.05) & (x >= 0.27) & (z < 0.01),
    'dikey kuyruk': (z > R * 1.05) & (x > 0.25),
}
bolge['gövde'] = ~np.any(list(bolge.values()), axis=0)
print('yüz merkezinin STL\'ye uzaklığı (mm): ortanca / %95 / en büyük')
for ad, mk in bolge.items():
    print(f'  {ad:28s} {np.median(d[mk]) * 1e3:7.3f} {np.percentile(d[mk], 95) * 1e3:7.3f} {d[mk].max() * 1e3:7.3f}  '
          f'({mk.sum()} yüz)')

# Kanatta orta yüzey: 4 mm x 4 mm kutularda üst (n_z > 0.5) ve alt (n_z < -0.5) yüz z ortalamalarının yarı toplamı
print('kanat orta yüzeyi z (mm), x kutusuna göre (sağ+sol kanat, |y| > R):')
kanat = (np.abs(y) > R * 1.05) & (x < 0.27) & (np.abs(z) < 0.01)
for x0 in np.arange(0.14, 0.27, 0.02):
    satir = []
    for y0, y1 in ((0.03, 0.06), (0.06, 0.09), (0.09, 0.115)):
        mk = kanat & (x >= x0) & (x < x0 + 0.02) & (np.abs(y) >= y0) & (np.abs(y) < y1)
        u, a_ = mk & (nrm[:, 2] > 0.5), mk & (nrm[:, 2] < -0.5)
        satir.append(f'{(z[u].mean() + z[a_].mean()) / 2 * 1e3:+7.3f}' if u.any() and a_.any() else '      -')
    print(f'  x {x0:.2f}-{x0 + 0.02:.2f}:  |y| 0.03-0.06 {satir[0]}   0.06-0.09 {satir[1]}   0.09-0.115 {satir[2]}')

# Üstten harita: uzaklık 0 .. 0.5 mm
OL, D1 = 3000, 0.5e-3
G, H = int(0.38 * OL), int(0.25 * OL)
resim = Image.new('RGB', (G + 20, H + 60), 'white')
ciz = ImageDraw.Draw(resim)
for f, u, dd in zip(yuz, nrm[:, 2] > 0.3, d):
    if u:
        s = min(dd / D1, 1)
        ciz.polygon([(10 + px * OL, 40 + (0.125 - py) * OL) for px, py in nok[f][:, :2]],
                    fill=(int(230 * s + 25 * (1 - s)), int(60 + 140 * (1 - s)), int(200 * (1 - s))))
yazi = ImageFont.truetype('arial.ttf', 18)
ciz.text((10, 8), f'{sys.argv[1]}: yüz merkezinin STL\'ye uzaklığı, üstten (mavi 0, kırmızı ≥ 0.5 mm)', fill='black',
         font=yazi)
resim.save(os.path.join(klasor, 'sadakat.png'))
print('yazıldı', os.path.join(klasor, 'sadakat.png'))
