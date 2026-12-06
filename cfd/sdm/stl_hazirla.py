"""SDM CFD yüzeyi: veri/sdm/cad/sdm_l.STL (SDM-L, metre, SolidWorks ekseni) -> sablon/constant/triSurface/sdm_s.stl
(SDM-S = 0.375 × SDM-L, metre, x arkaya, y sağa, z yukarı, başlangıç burun ucu). Düz taban diski ayrı katı ('taban'), geri
kalanı 'govde': CA tabanlı ve tabansız raporlanır (TM-86717'de taban basıncı düzeltmesi yok). 'sting' seçeneği: taban halka
(mevcut çevre köşelerine bağlı), içinde çapı taban çapının %75'i olan (TM-86717) 0.5 m sting ve uç kapağı ('sting'). 'v2'
seçeneği: taşıyıcı yüzeyler ayrı katı ('kanat', ağda daha ince): gövde yarıçapı dışındaki kanat, LEX ve yatay kuyruk ile gövde
üstündeki dikey kuyruk. Çıktı sdm_s[_v2][_sting].stl. Yazmadan önce su geçirmezlik, hacim, taban alanı ve sınır kutusu
denetlenir. Kullanım: python -I stl_hazirla.py [v2] [sting]"""
import math
import os
import sys

import numpy as np

KOK = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(KOK, 'veri'))
import stl_olcu   # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
OLCEK, IN = 0.375, 0.0254
L, R = 37.122 * IN * OLCEK, 5.303 / 2 * IN * OLCEK     # gövde boyu ve taban yarıçapı (m)
V_CAD = 773.757 * (IN * OLCEK) ** 3                    # sdm_cad.py birleşik gövde hacmi, ölçekli (m³)
R_S, L_S, N_S = 0.75 * R, 0.5, 50                      # sting yarıçapı, boyu (tünelde dört kanat veteri sonra kaide), boy bölümü
sting, v2 = 'sting' in sys.argv[1:], 'v2' in sys.argv[1:]


def normal(t):
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    return n / np.linalg.norm(n, axis=1)[:, None]


def yonlu(t, dis):
    """Üçgenleri dış yön dis (n, 3) ile aynı tarafa bakacak şekilde çevirir."""
    ters = (normal(t) * dis).sum(axis=1) < 0
    t[ters] = t[ters][:, ::-1]
    return t


tri = stl_olcu.oku(os.path.join(KOK, 'veri', 'sdm', 'cad', 'sdm_l.STL'), 1 / OLCEK)
taban = (normal(tri)[:, 0] > 1 - 1e-6) & (np.abs(tri[..., 0] - L).max(axis=1) < 1e-6)   # STL köşeleri float32
alan = lambda t: (np.linalg.norm(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]), axis=1) / 2).sum()
katilar = {'govde': tri[~taban], 'taban': tri[taban]}
v_bek, a_bek = V_CAD, math.pi * R ** 2

if sting:
    sayi = {}
    for t in tri[taban]:
        for a, b in ((0, 1), (1, 2), (2, 0)):
            k = tuple(sorted((tuple(t[a]), tuple(t[b]))))
            sayi[k] = sayi.get(k, 0) + 1
    cevre = np.array(sorted({p for k, c in sayi.items() if c == 1 for p in k}, key=lambda p: math.atan2(p[2], p[1])))
    th = np.arctan2(cevre[:, 2], cevre[:, 1])
    j = np.roll(np.arange(len(th)), -1)
    halka = lambda x, r: np.c_[np.full(len(th), x), r * np.cos(th), r * np.sin(th)]
    ic = halka(L, R_S)
    dortgen = lambda a, b, c, d: np.concatenate([np.stack([a, b, c], 1), np.stack([a, c, d], 1)])
    xs = np.linspace(L, L + L_S, N_S + 1)
    sil = np.concatenate([dortgen(halka(x0, R_S), halka(x0, R_S)[j], halka(x1, R_S)[j], halka(x1, R_S))
                          for x0, x1 in zip(xs, xs[1:])])
    uc = halka(L + L_S, R_S)
    kapak = np.stack([np.tile([L + L_S, 0.0, 0.0], (len(th), 1)), uc, uc[j]], 1)
    katilar['taban'] = yonlu(dortgen(cevre, cevre[j], ic[j], ic), np.array([[1.0, 0, 0]]))
    radyal = sil.mean(axis=1) * [0, 1, 1]
    katilar['sting'] = np.concatenate([yonlu(sil, radyal), yonlu(kapak, np.array([[1.0, 0, 0]]))])
    v_bek, a_bek = V_CAD + math.pi * R_S ** 2 * L_S, math.pi * (R ** 2 - R_S ** 2)
    print(f'çevre köşesi {len(th)}, sting yarıçapı {R_S * 1e3:.2f} mm, boyu {L_S} m')

if v2:   # gövde silindirinde |y| ≤ R: R'nin dışı kanat, LEX ve yatay kuyruk; dikey kuyruk gövde üstünde ve kanopinin gerisinde
    g = katilar['govde']
    m = g.mean(axis=1)
    k = (np.abs(m[:, 1]) > 1.02 * R) | ((m[:, 2] > 1.02 * R) & (m[:, 0] > 0.25))
    katilar = {'govde': g[~k], 'kanat': g[k], **{a: t for a, t in katilar.items() if a != 'govde'}}

hepsi = np.concatenate(list(katilar.values()))
kenar, acik = stl_olcu.su_gecirmez(hepsi, 1e-9)
v = stl_olcu.hacim(hepsi)
print(f'üçgen {len(hepsi)} ({", ".join(f"{a} {len(t)}" for a, t in katilar.items())}); kenar {kenar}, '
      f'iki üçgende olmayan {acik}')
print(f'hacim {v:.6e} m³, beklenen {v_bek:.6e} ({(v / v_bek - 1) * 100:+.3f}%)')
print(f'taban alanı {alan(katilar["taban"]):.6e} m², beklenen {a_bek:.6e} ({(alan(katilar["taban"]) / a_bek - 1) * 100:+.3f}%)')
print('sınır kutusu x', hepsi[..., 0].min(), hepsi[..., 0].max(), 'y', hepsi[..., 1].min(), hepsi[..., 1].max(), 'z',
      hepsi[..., 2].min(), hepsi[..., 2].max())
if acik or abs(v / v_bek - 1) > 1e-3 or abs(alan(katilar['taban']) / a_bek - 1) > 1e-3:
    raise SystemExit('denetim geçmedi, STL yazılmadı')

cikti = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sablon', 'constant', 'triSurface',
                     'sdm_s' + '_v2' * v2 + '_sting' * sting + '.stl')
os.makedirs(os.path.dirname(cikti), exist_ok=True)
with open(cikti, 'w', newline='\n') as f:
    for ad, t in katilar.items():
        f.write(f'solid {ad}\n')
        for u, nn in zip(t, normal(t)):
            f.write(f' facet normal {nn[0]:.9e} {nn[1]:.9e} {nn[2]:.9e}\n  outer loop\n')
            for p in u:
                f.write(f'   vertex {p[0]:.9e} {p[1]:.9e} {p[2]:.9e}\n')
            f.write('  endloop\n endfacet\n')
        f.write(f'endsolid {ad}\n')
print('yazıldı', cikti)
